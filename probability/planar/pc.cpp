/**
 * @file pc.cpp
 * @brief Compute projected Gaussian probabilities in principal coordinates.
 * @author Watson
 */
#include <conjkit/pc.hpp>
#include <conjkit/errors.hpp>
#include "normal_interval.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace conjkit::pc {
bool valid_floor(double floor) noexcept {
    return std::isfinite(floor) && floor >= 0.;
}

bool valid_policy(CovariancePolicy policy, double floor) noexcept {
    return (policy == CovariancePolicy::cara && valid_floor(floor)) ||
           (policy == CovariancePolicy::strict && floor == 0.);
}

namespace {

static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);

/// Internal estimate or explicit numerical failure.
using Result = std::expected<Estimate, Error>;
using normal::density;
using normal::interval;
using normal::tail;

/**
 * @brief Validate inputs and rotate both moments into a common principal basis.
 * @param p Encounter plane with mean in meters and covariance in square meters.
 * @param radius Positive combined radius in meters.
 * @param audit Selected spectrum when principal variances were clipped.
 * @return Principal-axis diagnostics with mass pending, or a geometry error.
 */
Result axes(Plane p, double radius, const CovarianceAudit* audit = nullptr) noexcept {
    const auto [mx, my] = p.mean_m;
    if (!std::isfinite(mx) || !std::isfinite(my) || !std::isfinite(p.xx_m2) ||
        !std::isfinite(p.xy_m2) || !std::isfinite(p.yy_m2) || !std::isfinite(radius) || radius <= 0)
        return std::unexpected(Error::invalid_input);
    const double largest = std::max(p.xx_m2, p.yy_m2);
    if (p.xx_m2 <= 0 || p.yy_m2 <= 0 || std::abs(p.xy_m2) > largest)
        return std::unexpected(Error::not_positive_definite);

    // Normalize by a power of two before forming products. Compute the small
    // eigenvalue via the determinant to avoid subtracting near-equal quantities.
    const double scale = std::scalbn(1., std::ilogb(largest));
    const double x = p.xx_m2 / scale, y = p.yy_m2 / scale, b = p.xy_m2 / scale;
    const double bb = b * b;
    const double det = std::fma(x, y, -bb) + std::fma(-b, b, bb);
    if (det <= 0) return std::unexpected(Error::not_positive_definite);
    const double gap = std::hypot(x - y, 2 * b);
    // Reconstructing a rotated plane can lose significant digits in its smaller
    // variance. Preserve the selected spectrum at the quadrature range boundary.
    const bool clipped = audit && audit->remediated;
    const double major = clipped ? audit->adjusted_variances_m2[0] / scale : (x + y + gap) / 2.;
    const double minor = clipped ? audit->adjusted_variances_m2[1] / scale : det / major;
    if (minor <= 1e-10 * major) return std::unexpected(Error::ill_conditioned);

    // Pick the better scaled of the two columns of A - lambda_min I.
    double ax = std::abs(mx), ay = std::abs(my);
    if (b != 0 && gap > major / 2) {
        // For a well-separated spectrum the longer column (a-minor, b)
        // has length >= gap/sqrt(2). Rotate before normalization. Subtract
        // the small eigenvalue term last, and recover the rounding residual
        // of the b product when the two large terms nearly cancel.
        const double a = std::max(x, y);
        const double first = x >= y ? mx : my, second = x >= y ? my : mx;
        const double length = std::hypot(a - minor, b);
        const double bx = b * first, by = b * second;
        const double along = std::fma(a, first, by) + std::fma(b, second, -by);
        const double across = std::fma(a, second, -bx) - std::fma(b, first, -bx);
        ax = std::abs(std::fma(-minor, first, along) / length);
        ay = std::abs(std::fma(-minor, second, across) / length);
    } else if (gap > 0) {
        // Divide by the gap first so even subnormal candidate columns
        // have order-one components when computing the Euclidean norm.
        const double u = x >= y ? 1 + (x - y) / gap : (2 * b) / gap;
        const double v = x >= y ? (2 * b) / gap : 1 + (y - x) / gap;
        const double length = std::hypot(u, v);
        const double c = u / length, s = v / length;
        ax = std::abs(std::fma(c, mx, s * my));
        ay = std::abs(std::fma(c, my, -s * mx));
    }
    const double root = std::sqrt(scale);
    const double sx =
        clipped ? std::sqrt(audit->adjusted_variances_m2[0]) : root * std::sqrt(major);
    const double sy =
        clipped ? std::sqrt(audit->adjusted_variances_m2[1]) : root * std::sqrt(minor);
    if (!std::isfinite(ax) || !std::isfinite(ay) || radius / sy > 1e4 ||
        (ax - radius) / sx > tail || (ay - radius) / sy > tail)
        return std::unexpected(Error::numerical_range);
    return Estimate{0, {sx, sy}, {ax, ay}, gap / major, 0, 0};
}

/**
 * @brief Reject underflow, saturation and out-of-domain results.
 * @param estimate Principal-axis and refinement diagnostics.
 * @param mass Calculated probability.
 * @return Complete estimate or a numerical range failure.
 */
Result finish(Estimate estimate, double mass) noexcept {
    if (!std::isfinite(mass) || mass < 0 || mass > 1)
        return std::unexpected(Error::numerical_range);
    if (!std::isnormal(mass)) return std::unexpected(Error::underflow);
    if (mass == 1.) return std::unexpected(Error::saturation);
    estimate.probability = mass;
    return estimate;
}

/** @brief Disk chord integrand in standardized principal coordinates. */
struct Chords {
    double low;        ///< Start of the retained interval in minor-axis sigmas.
    double span;       ///< Retained interval length in minor-axis sigmas.
    double trim_left;  ///< Omitted length below the interval in minor-axis sigmas.
    double trim_right; ///< Omitted length above the interval in minor-axis sigmas.
    double axis_ratio; ///< Ratio of minor to major standard deviation.
    double broad_mean; ///< Absolute major-axis mean in major-axis sigmas.

    /**
     * @brief Multiply the chord mass by the marginal density and coordinate Jacobian.
     * @param theta Transformed integration angle between zero and pi radians.
     * @return Probability per radian.
     */
    double operator()(double theta) const noexcept {
        // t spans the useful part of the narrow axis. The sine-squared
        // substitution removes the chord's square-root endpoint singularity.
        const double s = std::sin(0.5 * theta), c = std::cos(0.5 * theta);
        const double left = span * s * s, right = span * c * c;
        const double t = low + left;
        // Distances to both untrimmed endpoints keep a nearly tangent
        // chord resolved even when its y coordinate rounds to the radius.
        const double h = axis_ratio * std::sqrt(trim_left + left) * std::sqrt(trim_right + right);
        return span * s * c * density(t) * interval(broad_mean, h);
    }
};

/// Positive nodes of the 8-point Gauss-Legendre rule on [-1, 1].
constexpr std::array nodes{0.183434642495649805, 0.525532409916328986, 0.796666477413626740,
                           0.960289856497536232};
/// Quadrature weights for the positive nodes and their reflections.
constexpr std::array weights{0.362683783378361983, 0.313706645877887287, 0.222381034453374471,
                             0.101228536290376259};

/**
 * @brief Integrate disk chords across the transformed interval with compensated summation.
 * @param chords Standardized disk geometry.
 * @param panels Positive number of equal angular panels.
 * @return Disk mass estimate for this panel count.
 */
double integrate(const Chords& chords, unsigned panels) noexcept {
    const double half = std::numbers::pi / (2 * panels);
    double sum = 0, correction = 0;
    for (unsigned i = 0; i < panels; ++i) {
        const double center = (2 * i + 1) * half;
        for (unsigned k = 0; k < nodes.size(); ++k) {
            const double step = nodes[k] * half;
            const double term = weights[k] * (chords(center + step) + chords(center - step));
            const double adjusted = term - correction;
            const double next = sum + adjusted;
            correction = (next - sum) - adjusted;
            sum = next;
        }
    }
    return half * sum;
}

/// @brief Integrate a disk using the validated principal geometry.
/// @param plane Actual projected moments used for the isotropic check.
/// @param radius_m Combined hard-body radius in meters.
/// @param result Prepared axes, including any existing quadrature work.
/// @return Disk mass or the cause of failure.
Result integrate_disk(Plane plane, double radius_m, Result result) noexcept {
    if (!result) return result;
    const auto [sx, sy] = result->sigma_m;
    const auto [mx, my] = result->absolute_mean_m;
    const double r = radius_m / sy;
    if (plane.xx_m2 == plane.yy_m2 && plane.xy_m2 == 0 && mx == 0 && my == 0) {
        result->refinement_delta = 0.;
        const double exponent = .5 * r * r;
        result->log_complement = -exponent;
        const double mass = -std::expm1(-exponent);
        // The Rayleigh complement is exp(-exponent). For exponent >= 37
        // it is smaller than the spacing immediately below one. Retain the
        // rounded result and distinguish it from a quadrature saturation.
        if (mass == 1. && exponent >= 37.) {
            result->probability = 1.;
            result->rounded_one = true;
            return result;
        }
        return finish(*result, mass);
    }

    const double a = (my - radius_m) / sy;
    const double b = my / sy + r;
    const double low = std::max(a, -tail), high = std::min(b, tail);
    // Subtracting b-a can erase a very small disk displaced from the origin.
    const double span = a == low && b == high ? 2 * r : high - low;
    if (span <= 0) return std::unexpected(Error::numerical_range);
    const Chords chords{low, span, low - a, b - high, sy / sx, mx / sx};

    double previous = 0;
    unsigned stable = 0;
    for (unsigned n = 1; n <= 1024; n *= 2) {
        if (4 * n < span) continue;
        const double mass = integrate(chords, n);
        result->evaluations += 8 * n;
        result->refinement_delta = std::abs(mass - previous);
        if (mass > 0 && result->refinement_delta <= 2e-13 * mass) {
            if (++stable == 2) return finish(*result, mass);
        } else {
            stable = 0;
        }
        previous = mass;
    }
    if (previous >= 0 && previous < std::numeric_limits<double>::min())
        return std::unexpected(Error::underflow);
    return std::unexpected(std::isnormal(previous) ? Error::no_convergence
                                                   : Error::numerical_range);
}

/// @brief Integrate independent principal marginals over a square.
/// @param radius_m Half-width in meters.
/// @param result Prepared principal geometry.
/// @return Square mass or the cause of failure.
Result integrate_square(double radius_m, Result result) noexcept {
    if (!result) return result;
    const auto [mx, my] = result->absolute_mean_m;
    if ((mx != 0 || my != 0) &&
        result->relative_eigengap <= std::sqrt(std::numeric_limits<double>::epsilon()))
        return std::unexpected(Error::ambiguous_axes);
    const auto [sx, sy] = result->sigma_m;
    return finish(*result, interval(mx / sx, radius_m / sx) * interval(my / sy, radius_m / sy));
}
} // namespace

Result disk(Plane plane, HardBodyRadius radius) noexcept {
    const double radius_m = radius.meters;
    return integrate_disk(plane, radius_m, axes(plane, radius_m));
}

Result principal_square(Plane plane, HardBodyRadius radius) noexcept {
    const double radius_m = radius.meters;
    return integrate_square(radius_m, axes(plane, radius_m));
}

/// @brief Match the disk area by changing the half-width before projecting.
std::expected<Estimate, Error> principal_equal_area_square(Plane plane,
                                                           HardBodyRadius radius) noexcept {
    const double radius_m = radius.meters;
    return principal_square(plane, HardBodyRadius{radius_m * (std::sqrt(std::numbers::pi) * .5)});
}
namespace {
/// @brief Compute the principal variances without cancellation in the smaller magnitude root.
/// @param p Supplied projected covariance in square meters.
/// @return Major and minor variances, including a negative sign for an indefinite input.
std::array<double, 2> spectrum(Plane p) noexcept {
    if (p.xy_m2 == 0.) return {std::max(p.xx_m2, p.yy_m2), std::min(p.xx_m2, p.yy_m2)};
    const auto maximum = std::max({std::abs(p.xx_m2), std::abs(p.xy_m2), std::abs(p.yy_m2)});
    const double scale = std::scalbn(1., std::ilogb(maximum));
    const double x = p.xx_m2 / scale, y = p.yy_m2 / scale, b = p.xy_m2 / scale;
    const double bb = b * b;
    const double det = std::fma(x, y, -bb) + std::fma(-b, b, bb);
    const double trace = x + y;
    const double gap = std::hypot(x - y, 2 * b);
    if (trace >= 0.) {
        const double major = .5 * (trace + gap);
        return {major * scale, (det / major) * scale};
    }
    const double minor = .5 * (trace - gap);
    return {(det / minor) * scale, minor * scale};
}
} // namespace

/// @brief Check a scaled determinant and lift deficient variances only when requested.
std::expected<Conditioned, Error> condition(Plane p, double floor) noexcept {
    if (!std::isfinite(p.mean_m[0]) || !std::isfinite(p.mean_m[1]) || !std::isfinite(p.xx_m2) ||
        !std::isfinite(p.xy_m2) || !std::isfinite(p.yy_m2) || !valid_floor(floor))
        return std::unexpected(Error::invalid_input);
    const auto original = spectrum(p);
    if (!std::isfinite(original[0]) || !std::isfinite(original[1]))
        return std::unexpected(Error::numerical_range);
    const double maximum =
        std::max({std::abs(p.xx_m2), std::abs(p.xy_m2), std::abs(p.yy_m2), floor});
    if (maximum == 0) return std::unexpected(Error::not_positive_definite);
    const double scale = std::scalbn(1., std::ilogb(maximum));
    const double a = p.xx_m2 / scale, b = p.xy_m2 / scale, d = p.yy_m2 / scale;
    const double gap = std::hypot(a - d, 2 * b), major = (a + d + gap) * .5;
    auto determinant = [](Plane q, double divisor) {
        const double cross = q.xy_m2 / divisor, square = cross * cross;
        return std::fma(q.xx_m2 / divisor, q.yy_m2 / divisor, -square) +
               std::fma(-cross, cross, square);
    };
    auto det = determinant(p, scale);
    const bool positive = original[1] > 0.;
    if (!positive && floor == 0) return std::unexpected(Error::not_positive_definite);
    const bool repair = floor > 0 && original[1] < floor;
    if (repair) {
        if (major <= floor / scale) {
            p.xx_m2 = p.yy_m2 = floor;
            p.xy_m2 = 0.;
        } else {
            // Retain the major eigenvector and replace the smaller eigenvalue.
            const double u = a >= d ? gap + (a - d) : 2 * b, v = a >= d ? 2 * b : gap + (d - a);
            const double norm = std::hypot(u, v);
            if (!(norm > 0)) return std::unexpected(Error::numerical_range);
            const double x = u / norm, y = v / norm, span = major - floor / scale;
            p.xx_m2 = std::fma(x * x, span, floor / scale) * scale;
            p.xy_m2 = x * y * span * scale;
            p.yy_m2 = std::fma(y * y, span, floor / scale) * scale;
        }
        det = determinant(p, scale);
    }
    if (!std::isfinite(det) || det <= 0) return std::unexpected(Error::numerical_range);
    CovarianceAudit audit{original,  original,
                          floor,     positive,
                          repair,    floor > 0. ? CovariancePolicy::cara : CovariancePolicy::strict,
                          floor > 0.};
    if (repair)
        for (auto& variance : audit.adjusted_variances_m2)
            variance = std::max(floor, variance);
    return Conditioned{p, positive, repair, audit};
}

std::expected<Conditioned, Error> condition(Plane p, HardBodyRadius radius, Conditioning method,
                                            CovariancePolicy policy, double floor) noexcept {
    const double radius_m = radius.meters;
    if (!(radius_m > 0.) || !std::isfinite(radius_m) || !valid_policy(policy, floor) ||
        method > Conditioning::elrod)
        return std::unexpected(Error::invalid_input);
    if (policy == CovariancePolicy::strict || floor > 0.) return condition(p, floor);

    const auto raw = condition(p);
    if (!raw && raw.error() != Error::not_positive_definite) return raw;
    if (method == Conditioning::principal && !raw && !(spectrum(p)[0] > 0.))
        return std::unexpected(Error::not_positive_definite);
    if (method == Conditioning::elrod && raw) {
        auto unchanged = *raw;
        unchanged.audit.policy = policy;
        return unchanged;
    }
    // PcElrod retries only when the repaired covariance cannot be factored. The other
    // algorithms apply the first threshold even to positive but narrow distributions.
    constexpr std::array factors{1.e-4, 3.e-4, 1.e-3, 3.e-3, 1.e-2, 3.e-2};
    for (double factor : factors) {
        const double sigma = factor * radius_m;
        const double threshold = sigma * sigma;
        if (!std::isfinite(threshold)) return std::unexpected(Error::numerical_range);
        auto adjusted = condition(p, threshold);
        if (adjusted) {
            adjusted->audit.policy = policy;
            adjusted->audit.explicit_floor = false;
            return adjusted;
        }
        if (method != Conditioning::elrod) return adjusted;
    }
    return std::unexpected(Error::numerical_range);
}

namespace {
/// @brief Integrate the major-axis marginal density and minor-axis conditional chord.
/// @param e Principal axes and mean magnitudes.
/// @param radius Radius in meters.
/// @param n Positive order of the second-kind Gauss-Chebyshev rule.
/// @return Integrated mass for this order.
double fixed_circle(const Estimate& e, double radius, int n) noexcept {
    const auto [sx, sy] = e.sigma_m;
    const auto [mx, my] = e.absolute_mean_m;
    const double step = std::numbers::pi / (n + 1);
    double sum = 0., lost = 0.;
    for (int k = 1; k <= n; ++k) {
        const double theta = step * k;
        const double x = std::cos(theta), y = std::sin(theta);
        const double term =
            y * density(std::fma(radius, x, mx) / sx) * interval(my / sy, y * (radius / sy));
        const double v = term - lost, next = sum + v;
        lost = (next - sum) - v;
        sum = next;
    }
    return (step * (radius / sx)) * sum;
}
} // namespace

/// @brief Report every rejected fixed rule even if the adaptive calculation succeeds.
std::expected<PrincipalEstimate, Error> principal_circle(Plane p, HardBodyRadius radius,
                                                         PrincipalOptions options) noexcept {
    const double radius_m = radius.meters;
    if (!options.valid()) return std::unexpected(Error::invalid_input);
    // The integration below follows CARA's integer: -1 and 0 are squares, 1 is the adaptive
    // disk and a larger value is the order of the fixed rule.
    const PrincipalMode requested = options.mode;
    const int mode = requested.cara();
    const auto c = condition(p, radius, Conditioning::principal, options.covariance_policy,
                             options.minimum_variance_m2);
    if (!c) return error_of(c);
    p = c->plane;
    if (!requested.disk()) {
        const double width = mode == 0 ? radius_m * (std::sqrt(std::numbers::pi) * .5) : radius_m;
        auto square = integrate_square(width, axes(p, width, &c->audit));
        if (!square) return error_of(square);
        return PrincipalEstimate{*square, *c, requested, requested, false, false};
    }
    auto e = axes(p, radius_m, &c->audit);
    if (!e) return error_of(e);
    const double m = e->absolute_mean_m[0], sigma = e->sigma_m[0];
    const bool clip =
        (m - radius_m) / sigma <= -4 || (m + radius_m - std::max(0., m - radius_m)) / sigma >= 4;
    if (mode > 1 && !clip) {
        const double coarse = fixed_circle(*e, radius_m, mode / 2);
        const double fine = fixed_circle(*e, radius_m, mode);
        e->evaluations = static_cast<unsigned>(mode + mode / 2);
        e->refinement_delta = std::abs(coarse - fine);
        if (std::isnormal(fine) && fine > 0 && fine < 1 && e->refinement_delta <= 2e-13 * fine &&
            mode >= 4 * (radius_m / e->sigma_m[1])) {
            e->probability = fine;
            return PrincipalEstimate{*e, *c, requested, requested, false, false};
        }
    }
    if (mode > 1 && !options.adaptive_fallback) return std::unexpected(Error::no_convergence);
    auto adaptive = integrate_disk(p, radius_m, e);
    if (!adaptive) return error_of(adaptive);
    return PrincipalEstimate{*adaptive, *c, requested, PrincipalMode::adaptive(), mode > 1, clip};
}
} // namespace conjkit::pc
