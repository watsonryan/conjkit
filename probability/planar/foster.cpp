/**
 * @file foster.cpp
 * @brief Integrate conditional Gaussian chord masses in miss-aligned coordinates.
 * @author Watson
 */
#include <conjkit/foster.hpp>
#include <conjkit/pc.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace conjkit::pc {
namespace {
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);

/// @brief Local result type for the requested region and its diagnostics.
using Result = std::expected<FosterEstimate, FosterError>;

/// @brief Marginal standard deviations beyond which binary64 normal mass underflows.
constexpr double tail = 39.;
/// @brief Standard normal density at zero.
constexpr double normalizer = std::numbers::inv_sqrtpi / std::numbers::sqrt2;

/**
 * @brief Orient the x axis along the projected mean and condition Y on X.
 * @param p Mean and covariance in a common orthonormal basis.
 * @param radius Combined radius in meters.
 * @param options Requested shape and zero-miss behavior.
 * @param audit Selected principal variances for a remediated plane.
 * @return Validated geometry with probability pending or a failure reason.
 */
Result geometry(Plane p, double radius, FosterOptions options,
                const CovarianceAudit& audit) noexcept {
    const auto [mx, my] = p.mean_m;
    const auto region = options.region;
    if (!std::isfinite(mx) || !std::isfinite(my) || !std::isfinite(p.xx_m2) ||
        !std::isfinite(p.xy_m2) || !std::isfinite(p.yy_m2) || !std::isfinite(radius) ||
        radius <= 0 || !options.valid_mesh())
        return std::unexpected(FosterError::invalid_input);

    double c = 1., s = 0.;
    const double distance = std::hypot(mx, my);
    if (distance > 0) {
        const double scale = std::max(std::abs(mx), std::abs(my));
        const double a = mx / scale, b = my / scale;
        const double norm = std::hypot(a, b);
        c = a / norm;
        s = b / norm;
    } else if (region != FosterRegion::circle && options.zero_miss == ZeroMiss::reject_square) {
        return std::unexpected(FosterError::undefined_axis);
    }

    const double largest = std::max(p.xx_m2, p.yy_m2);
    if (p.xx_m2 <= 0 || p.yy_m2 <= 0 || std::abs(p.xy_m2) > largest)
        return std::unexpected(FosterError::covariance);
    const double scale = std::scalbn(1., std::ilogb(largest));
    const double x = p.xx_m2 / scale, y = p.yy_m2 / scale, b = p.xy_m2 / scale;
    const double bb = b * b;
    // Keep the floor exactly when rotating a narrow distribution into the miss basis.
    const auto& variances = audit.adjusted_variances_m2;
    const double major =
        audit.remediated ? variances[0] / scale : (x + y + std::hypot(x - y, 2 * b)) / 2;
    const double det = audit.remediated ? major * (variances[1] / scale)
                                        : std::fma(x, y, -bb) + std::fma(-b, b, bb);
    if (det <= 1e-10 * major * major) return std::unexpected(FosterError::covariance);

    // Use the larger diagonal as a pivot. This expresses the projected
    // variance as a sum of squares even for a nearly minor-axis miss.
    const double pivot = std::max(x, y);
    const double u = x >= y ? std::fma(x, c, b * s) : std::fma(y, s, b * c);
    const double v = x >= y ? std::fma(-x, s, b * c) : std::fma(y, c, -b * s);
    const double dx = x >= y ? s : c;
    const double dy = x >= y ? c : -s;
    const double xx = std::fma(u, u, det * dx * dx) / pivot;
    const double xy = std::fma(u, v, det * dx * dy) / pivot;
    const double sigma_x = std::sqrt(scale) * std::sqrt(xx);
    const double conditional_sigma = std::sqrt(scale) * std::sqrt(det / xx);
    const double width = region == FosterRegion::equal_area_square
                             ? radius * (std::sqrt(std::numbers::pi) * .5)
                             : radius;
    const double minor_sigma =
        audit.remediated ? std::sqrt(variances[1]) : std::sqrt(scale) * std::sqrt(det / major);
    if (!std::isfinite(distance) || width / minor_sigma > 1e4 ||
        (distance - width) / sigma_x >= tail || width / sigma_x == 0 ||
        width / conditional_sigma == 0)
        return std::unexpected(FosterError::numerical_range);
    return FosterEstimate{0,       region, distance, {c, s},      width, sigma_x, conditional_sigma,
                          xy / xx, 0,      0,        std::nullopt};
}

/**
 * @brief Integrate the standard normal between center minus and plus half.
 * @param center Absolute standardized conditional mean.
 * @param half Standardized chord half-width.
 * @return Probability of the symmetric chord given one value of X.
 */
double chord(double center, double half) noexcept {
    if (center - half >= tail || half == 0) return 0.;
    if (half * (1 + center) < .025) {
        // Four-point Gauss-Legendre quadrature avoids differencing adjacent
        // CDF values. Pair densities at opposite offsets before weighting.
        const double u = .339981043584856265 * half, v = .861136311594052575 * half;
        const double sum = .652145154862546143 * std::exp(-.5 * u * u) * std::cosh(center * u) +
                           .347854845137453857 * std::exp(-.5 * v * v) * std::cosh(center * v);
        return 2 * half * normalizer * std::exp(-.5 * center * center) * sum;
    }
    const double lo = (center - half) / std::numbers::sqrt2;
    const double hi = (center + half) / std::numbers::sqrt2;
    if (lo < 0) return .5 * (std::erf(hi) + std::erf(-lo));
    return .5 * (std::erfc(lo) - std::erfc(hi));
}

/// @brief Dimensionless parameters for q = x / half-width.
struct Model {
    double length; ///< Half-width divided by the marginal standard deviation.
    double height; ///< Half-width divided by the conditional standard deviation.
    double offset; ///< Miss distance divided by the marginal standard deviation.
    double edge;   ///< Standardized coordinate of the positive x boundary.
    double slope;  ///< Absolute conditional shift in sigmas per marginal sigma.
    bool circular; ///< True for circular chords, false for constant-height strips.

    /**
     * @brief Apply the double-exponential change of variable to one strip.
     * @param a Lower normalized x coordinate.
     * @param b Upper normalized x coordinate.
     * @param t Tanh-sinh quadrature coordinate in [-4,4].
     * @return Joint density integrated over Y, multiplied by the x Jacobian.
     */
    double sample(double a, double b, double t) const noexcept {
        const double z = std::exp(-std::numbers::pi * std::sinh(std::abs(t)));
        const double fraction = z / (1 + z);
        const double span = b - a;
        const double shift = span * fraction;
        const double q = t >= 0 ? b - shift : a + shift;
        // Retain distances to the endpoints even if q rounds to +1 or -1.
        const double right = t >= 0 ? (1 - b) + shift : (1 - a) - shift;
        const double left = t >= 0 ? (1 + b) - shift : (1 + a) + shift;
        const double x = q > .5 ? std::fma(-length, right, edge) : std::fma(length, q, -offset);
        if (std::abs(x) >= tail) return 0.;
        const double half = circular ? height * std::sqrt(right * left) : height;
        const double jacobian = std::numbers::pi * std::cosh(t) * fraction * (1 - fraction) * span;
        return length * jacobian * normalizer * std::exp(-.5 * x * x) *
               chord(slope * std::abs(x), half);
    }
};

/// @brief Endpoints plus at most four interior split points.
struct Grid {
    std::array<double, 6> edges{-1., 1.}; ///< Ordered normalized x coordinates.
    unsigned count{2};                    ///< Number of initialized edges.

    /**
     * @brief Insert a distinct interior breakpoint in increasing order.
     * @param q Candidate normalized x coordinate.
     */
    void split(double q) noexcept {
        if (!(q > -1 && q < 1)) return;
        unsigned i = 1;
        while (edges[i] < q)
            ++i;
        if (edges[i] == q) return;
        for (unsigned j = count; j > i; --j)
            edges[j] = edges[j - 1];
        edges[i] = q;
        ++count;
    }
};

/**
 * @brief Split at the marginal mode, closest approach of the conditional mean to the
 * chord interior and crossings with the two region boundaries.
 * @param m Scaled model parameters.
 * @return At most five intervals covering the entire projected diameter.
 */
Grid partition(const Model& m) noexcept {
    Grid grid;
    const double mode = m.offset >= m.length ? 1. : m.offset / m.length;
    grid.split(mode);
    const double b = m.slope * m.length, d = m.slope * m.offset;
    if (b == 0.) return grid;
    if (m.circular) {
        // The conditional mean touches a chord end when
        // (b*q - d)^2 = height^2 * (1 - q^2).
        const double norm = std::hypot(m.height, b);
        const double cosine = b / norm;
        grid.split(std::min(mode, cosine));
        if (d <= norm) {
            const double middle = cosine * (d / norm);
            const double half = (m.height / norm) * std::sqrt((norm - d) / norm * (1 + d / norm));
            grid.split(middle - half);
            grid.split(middle + half);
        }
    } else {
        grid.split((d - m.height) / b);
        grid.split((d + m.height) / b);
    }
    return grid;
}

/**
 * @brief Advance the nested trapezoidal rule by reusing all previous samples.
 * @param model Conditional normal and collision region.
 * @param grid Initial split points for resolving narrow conditional transitions.
 * @param level Mesh halving count, zero for the initial rule.
 * @param[in,out] result Estimate and cumulative number of transformed samples.
 */
void integrate(const Model& model, const Grid& grid, unsigned level,
               FosterEstimate& result) noexcept {
    const int limit = 8 << level;
    const double step = 4. / limit;
    double sum = 0., lost = 0.;
    for (unsigned j = 1; j < grid.count; ++j) {
        for (int i = level ? 1 - limit : -limit; i <= limit; i += level ? 2 : 1) {
            const double weight = std::abs(i) == limit ? .5 : 1.;
            const double value = weight * model.sample(grid.edges[j - 1], grid.edges[j], i * step);
            const double add = value - lost;
            const double next = sum + add;
            lost = (next - sum) - add;
            sum = next;
            ++result.evaluations;
        }
    }
    const double previous = result.probability;
    result.probability = .5 * previous + step * sum;
    result.refinement_delta = std::abs(result.probability - previous);
}
} // namespace

/** @brief Perform bounded double-exponential quadrature without a fallback kernel. */
Result foster(Plane plane, HardBodyRadius radius, FosterOptions options) noexcept {
    const double radius_m = radius.meters;
    const double tolerance = options.relative_tolerance;
    if (!FosterOptions::valid_tolerance(tolerance))
        return std::unexpected(FosterError::invalid_input);
    const auto c = condition(plane, radius, Conditioning::foster, options.covariance_policy,
                             options.minimum_variance_m2);
    if (!c)
        return std::unexpected(c.error() == Error::invalid_input ? FosterError::invalid_input
                                                                 : FosterError::covariance);
    auto result = geometry(c->plane, radius_m, options, c->audit);
    if (!result) return result;
    const double w = result->half_width_m;
    const double sx = result->sigma_x_m, sy = result->conditional_sigma_m;
    const double d = result->miss_m;
    const Model model{w / sx,
                      w / sy,
                      d / sx,
                      (w - d) / sx,
                      std::abs(result->conditional_slope) * sx / sy,
                      options.region == FosterRegion::circle};
    const Grid grid = partition(model);
    unsigned stable = 0;
    for (unsigned level = 0; level <= options.max_refinements; ++level) {
        integrate(model, grid, level, *result);
        const double mass = result->probability;
        if (!std::isfinite(mass)) return std::unexpected(FosterError::numerical_range);
        stable = level && result->refinement_delta <= tolerance * mass ? stable + 1 : 0;
        if (level >= 3 && stable >= 2 && mass > 0.) {
            if (!std::isnormal(mass) || mass >= 1 - 32 * std::numeric_limits<double>::epsilon())
                return std::unexpected(FosterError::numerical_range);
            result->conditioned = c->plane;
            result->positive_definite = c->positive_definite;
            result->remediated = c->remediated;
            result->audit = c->audit;
            const double area =
                (mass * std::max(sx, sy)) * std::min(sx, sy) * (2 * std::numbers::pi);
            if (std::isnormal(area)) result->integral_m2 = area;
            return result;
        }
    }
    if (!std::isnormal(result->probability)) return std::unexpected(FosterError::numerical_range);
    return std::unexpected(FosterError::no_convergence);
}
} // namespace conjkit::pc
