/**
 * @file rates_quadrature.cpp
 * @brief Integrate Gaussian inward flux and its time moments over the hard-body sphere.
 * @author Watson
 */
#include "rates_field.hpp"
#include "rates_math.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>

namespace conjkit::rates::detail {
namespace {
/// @brief One positive weight and abscissa on the interval [-1,1].
struct Node {
    double x{};      ///< Polar integration abscissa.
    double weight{}; ///< Gauss-Legendre weight.
};
/// @brief Storage for the maximum angular order.
using Rule = std::array<Node, 128>;

/**
 * @brief Generate a symmetric Gauss-Legendre rule by Newton iteration.
 * @param n Even degree from four through 128.
 * @return Abscissas and weights, with the first n entries used.
 */
Rule make_rule(unsigned n) noexcept {
    Rule rule{};
    for (unsigned k = 0; k < n / 2; ++k) {
        double x = std::cos(pi * (k + .75) / (n + .5)), derivative = 0.;
        for (unsigned it = 0; it < 12; ++it) {
            double a = 1, b = x;
            for (unsigned j = 2; j <= n; ++j) {
                const double next = ((2 * j - 1) * x * b - (j - 1) * a) / j;
                a = b;
                b = next;
            }
            derivative = n * (a - x * b) / (1 - x * x);
            const auto next = x - b / derivative;
            if (std::abs(next - x) <= std::numeric_limits<double>::epsilon()) break;
            x = next;
        }
        const double w = 2 / ((1 - x * x) * derivative * derivative);
        rule[k] = {-x, w};
        rule[n - 1 - k] = {x, w};
    }
    return rule;
}

/**
 * @brief Compute the radial mean of the conditional velocity.
 * @param f Gaussian surface field.
 * @param n Outward sphere normal.
 * @return Outward mean radial velocity in meters per second.
 */
double outward(const Field& f, Vec3 n) noexcept {
    return dot(n, add(f.origin, 1., apply_map(f.change, n)));
}

/**
 * @brief Compute the expected negative part of a normal radial velocity.
 * @param f Gaussian surface field.
 * @param n Outward unit normal.
 * @return Nonnegative inward speed in meters per second.
 */
double inward(const Field& f, Vec3 n) noexcept {
    const double mean = outward(f, n);
    double sigma{};
    if (f.cara_velocity) {
        const double variance = dot(n, apply_map(f.noise, n));
        if (!std::isfinite(variance)) return std::numeric_limits<double>::quiet_NaN();
        if (variance <= 0.) {
            ++f.nonpositive;
            if (variance < 0.) ++f.negative;
            return std::max(0., f.conditional_limit ? -mean : -dot(*f.cara_velocity, n));
        }
        sigma = std::sqrt(variance);
    } else {
        sigma = norm(apply_map(transpose(f.noise), n));
    }
    if (sigma == 0) return std::max(0., -mean);
    const double z = mean / sigma;
    if (z < -39) return -mean;
    if (z > 39) return 0.;
    const double density = std::exp(-.5 * z * z) / std::sqrt(2 * pi);
    if (z > 8.) {
        // Evaluate 1-z*Q(z)/phi(z) directly by the Laplace continued fraction.
        // Subtracting two separately rounded subnormal tails can reverse its sign.
        double tail = 0.;
        for (int i = 24; i > 0; --i)
            tail = i / (z + tail);
        return sigma * density * (tail / (z + tail));
    }
    return sigma * (density - .5 * z * std::erfc(z / std::numbers::sqrt2));
}

/**
 * @brief Compute the contribution at one surface normal.
 * @param f Gaussian surface field with optional quadratic time expansion.
 * @param n Outward unit normal.
 * @return Local entry mass or rate, then first and second raw time moments.
 */
std::expected<Vec3, Error> contribution(const Field& f, Vec3 n) noexcept {
    const auto residual = add(f.center, 1., apply_map(f.sphere, n));
    double q = dot(residual, residual);
    double mean = 0., variance = 0., log_scale = f.log_factor;
    if (f.earlier) {
        const auto increment = [&](const Field& neighbor) {
            const auto r = add(neighbor.center, 1., apply_map(neighbor.sphere, n));
            return (dot(r, r) - q) - 2 * (neighbor.log_factor - f.log_factor);
        };
        const double odd = dot(f.odd, n), even = dot(f.even, n);
        const double minus = increment(*f.earlier) + even - odd,
                     plus = increment(*f.later) + even + odd;
        const double curvature = minus + plus;
        if (!(curvature > 0)) return std::unexpected(Error::nonpositive_curvature);
        const double shift = (minus - plus) / (2 * curvature);
        variance = 2 * f.spacing * f.spacing / curvature;
        mean = f.spacing * shift;
        q = std::max(0., q - .5 * curvature * shift * shift);
        log_scale += .5 * (log_tau + std::log(variance));
    } else if (f.expansion) {
        const auto& e = *f.expansion;
        const auto dz = apply_map(e.first, residual);
        const auto shifted = add(e.velocity, 1., dz);
        const double linear = e.log_first - dot(residual, add(dz, 2., e.velocity));
        const double quadratic =
            e.log_second + dot(shifted, shifted) -
            dot(residual, add(e.acceleration, 1., apply_map(e.second, residual)));
        if (!std::isfinite(linear) || !std::isfinite(quadratic))
            return std::unexpected(Error::numerical_range);
        if (!(quadratic > 0)) return std::unexpected(Error::nonpositive_curvature);
        variance = 1. / quadratic;
        mean = -.5 * linear * variance;
        if (e.straight) {
            const auto miss = add(residual, -mean, e.velocity);
            q = dot(miss, miss);
        } else
            q = std::fma(.5 * linear, mean, q);
        log_scale += .5 * (log_tau + std::log(variance));
    }
    const double speed = inward(f, n);
    if (!std::isfinite(speed) || speed < 0 || !std::isfinite(q))
        return std::unexpected(Error::numerical_range);
    if (speed == 0.) return Vec3{};
    const double weight = std::exp(log_scale + std::log(speed) - .5 * q);
    const Vec3 values{weight, weight * mean, weight * (variance + mean * mean)};
    if (!finite(values)) return std::unexpected(Error::numerical_range);
    return values;
}

/**
 * @brief Find the endpoint of the inward meridian when a sign change is unique.
 * @param f Gaussian surface field.
 * @param direction Unit azimuthal direction perpendicular to the polar axis.
 * @return Integration endpoint in radians, pi when no split is used.
 */
double meridian_end(const Field& f, Vec3 direction) noexcept {
    if (!f.split) return pi;
    if (f.change == Covariance3{}) return .5 * pi;
    double left = 0., right = pi;
    for (unsigned i = 0; i < 48; ++i) {
        const auto mid = std::midpoint(left, right);
        const auto n = add(add({}, std::cos(mid), f.axis), std::sin(mid), direction);
        if (outward(f, n) < 0)
            left = mid;
        else
            right = mid;
    }
    return std::midpoint(left, right);
}

/// @brief Order the populated boundaries and collapse coincident angles.
/// @param[in,out] edges Only the angles generated for the current circle or meridian.
/// @return Number of distinct angles at the start of the span.
unsigned order_edges(std::span<double> edges) noexcept {
    std::ranges::sort(edges);
    return static_cast<unsigned>(std::ranges::unique(edges).begin() - edges.begin());
}

/// @brief Split polar and azimuthal angles at fixed distances in principal standard deviations.
/// @details The endpoints retain both Gaussian tails. A single normal contributes at most 26
/// edges per circle. Two transverse components, quadrants and the velocity horizon fit in 64.
struct Panels {
    std::array<double, 64> edges{}; ///< Adjacent boundaries in radians.
    unsigned count{};               ///< Number of entries in use.

    /// @brief Add both roots of a cosine projection on the complete unit circle.
    /// @param projection Normalized component of a surface point.
    /// @param phase Angular origin of the measured direction.
    void roots(double projection, double phase) {
        if (!(std::abs(projection) < 1.)) return;
        const double angle = std::acos(projection);
        for (const double t : {phase + angle, phase - angle}) {
            const auto u = std::fmod(t, 2. * pi);
            edges[count++] = u < 0. ? u + 2. * pi : u;
        }
    }

    /// @brief Add boundaries at resolved Gaussian distances for one projected coordinate.
    /// @param offset Signed displacement of the center in standard deviations.
    /// @param radius Projected circle radius in standard deviations.
    /// @param phase Absent for the polar interval, otherwise the axis angle on a full circle.
    void marginal(double offset, double radius, std::optional<double> phase = {}) {
        if (radius <= 4.) return;
        for (double z : {-32., -16., -8., -4., -2., -1., 0., 1., 2., 4., 8., 16., 32.}) {
            const double x = (z - offset) / radius;
            if (phase)
                roots(x, *phase);
            else if (std::abs(x) < 1.)
                edges[count++] = std::acos(x);
        }
    }

    /// @brief Order the distinct edges before integrating the intervening panels.
    void sort() { count = order_edges(std::span{edges}.first(count)); }
};

/// @brief Resolve narrow position density in principal coordinates without truncating the sphere.
/// @param f CARA position field with principal whitening rows.
/// @param rule Polar and azimuthal Gauss nodes on each panel.
/// @param order Number of nodes per panel.
/// @param push Accumulate one weighted direction or report an exhausted budget.
/// @return Success or the first integration failure.
std::expected<void, Error> principal_sphere(const Field& f, const Rule& rule, unsigned order,
                                            const auto& push) {
    auto axes = f.sphere;
    Vec3 scale{};
    for (unsigned k = 0; k < 3; ++k) {
        scale[k] = norm(axes[k]);
        if (!(scale[k] > 0. && std::isfinite(scale[k])))
            return std::unexpected(Error::numerical_range);
        for (double& x : axes[k])
            x /= scale[k];
    }
    const auto drift = apply_map(axes, *f.cara_velocity);
    Panels polar{{0., .5 * pi, pi}, 3};
    polar.marginal(f.center[0], scale[0]);
    polar.sort();
    for (unsigned p = 1; p < polar.count; ++p) {
        const double half = .5 * (polar.edges[p] - polar.edges[p - 1]);
        for (unsigned i = 0; i < order; ++i) {
            const double theta = polar.edges[p - 1] + half * (1. + rule[i].x);
            const double st = std::sin(theta), ct = std::cos(theta);
            const auto axial = add({}, ct, axes[0]);
            Panels rings{{0., .5 * pi, pi, 1.5 * pi, 2. * pi}, 5};
            rings.marginal(f.center[1], scale[1] * st, 0.);
            rings.marginal(f.center[2], scale[2] * st, .5 * pi);
            const auto speed = st * std::hypot(drift[1], drift[2]);
            if (speed > 0.) rings.roots(-drift[0] * ct / speed, std::atan2(drift[2], drift[1]));
            rings.sort();
            for (unsigned q = 1; q < rings.count; ++q) {
                const double width = .5 * (rings.edges[q] - rings.edges[q - 1]);
                for (unsigned j = 0; j < order; ++j) {
                    const double phi = rings.edges[q - 1] + width * (1. + rule[j].x);
                    const auto n =
                        add(add(axial, st * std::cos(phi), axes[1]), st * std::sin(phi), axes[2]);
                    auto result = push(n, st * half * width * rule[i].weight * rule[j].weight);
                    if (!result) return result;
                }
            }
        }
    }
    return {};
}

/// @brief Split a meridian at radial variance zeros and velocity sign changes.
/// @param f Surface field with both positive and negative variance directions.
/// @param direction Azimuthal unit vector perpendicular to the polar axis.
/// @param[in,out] edges Initial conditional horizon and its two transition edges.
/// @return Number of distinct endpoints ordered from zero to pi.
unsigned mixed_edges(const Field& f, Vec3 direction, std::array<double, 8>& edges) noexcept {
    // At most four initial edges, pi, two variance zeros and one drift zero.
    unsigned count = f.split ? 4u : 1u;
    edges[count++] = pi;
    const auto append = [&](double angle) { edges[count++] = angle < 0. ? angle + pi : angle; };
    // n = u cos(theta) + v sin(theta). The radial variance is a constant
    // plus a sinusoid in 2 theta, even when the pole follows the drift.
    const auto u = apply_map(f.noise, f.axis), v = apply_map(f.noise, direction);
    const double a = dot(f.axis, u), b = dot(f.axis, v), c = dot(direction, v);
    const double x = std::midpoint(a, -c), offset = std::midpoint(a, c);
    const double length = std::hypot(x, b);
    if (length > 0. && std::abs(offset) <= length) {
        const double phase = std::atan2(b, x), root = std::acos(-offset / length);
        append(.5 * (phase + root));
        append(.5 * (phase - root));
    }
    if (!f.conditional_limit)
        append(std::atan2(-dot(*f.cara_velocity, f.axis), dot(*f.cara_velocity, direction)));
    return order_edges(std::span{edges}.first(count));
}

/**
 * @brief Integrate the polar angle and a uniform periodic azimuth grid.
 * @param f Gaussian surface field.
 * @param order Polar node count.
 * @param effective_fraction Effective fraction of solid angle supporting the integrated flux.
 * @param[in,out] spent Count of attempted nodes, even in a partial rule.
 * @param allowance Remaining angular node budget.
 * @param localized Use principal Gaussian panels to resolve very narrow CARA marginals.
 * @return Angularly integrated rate or mass and raw time moments.
 */
std::expected<Vec3, Error> sphere(const Field& f, unsigned order, double& effective_fraction,
                                  std::size_t& spent, std::size_t allowance,
                                  bool localized) noexcept {
    static const std::array rules{make_rule(4),  make_rule(8),  make_rule(16),
                                  make_rule(32), make_rule(64), make_rule(128)};
    const auto& rule = rules[std::countr_zero(order) - 2];
    std::array<Sum, 3> sums{};
    double maximum{}, squares{};
    const auto push = [&](Vec3 n, double w) -> std::expected<void, Error> {
        if (spent >= allowance) return std::unexpected(Error::work_limit);
        ++spent;
        const auto term = contribution(f, n);
        if (!term) return std::unexpected(term.error());
        for (int k = 0; k < 3; ++k)
            sums[k].push(w * (*term)[k]);
        const double amplitude = (*term)[0];
        if (amplitude > maximum) {
            const double ratio = maximum / amplitude;
            squares *= ratio * ratio;
            maximum = amplitude;
        }
        if (amplitude > 0) {
            const double ratio = amplitude / maximum;
            squares += w * ratio * ratio;
        }
        return {};
    };
    if (localized) {
        const auto result = principal_sphere(f, rule, order, push);
        if (!result) return std::unexpected(result.error());
    } else
        for (unsigned j = 0; j < 2 * order; ++j) {
            const double phi = pi * j / order;
            const auto direction = add(add({}, std::cos(phi), f.tangent), std::sin(phi), f.normal);
            const double horizon = meridian_end(f, direction);
            std::array<double, 8> edges{0., horizon - f.transition, horizon,
                                        horizon + f.transition};
            const unsigned count = f.mixed             ? mixed_edges(f, direction, edges)
                                   : f.transition > 0. ? 4u
                                                       : 2u;
            for (unsigned band = 0; band + 1 < count; ++band) {
                const double half = (edges[band + 1] - edges[band]) / 2.;
                if (half == 0.) continue;
                for (unsigned i = 0; i < order; ++i) {
                    // Quadratic approach to a variance zero removes the square-root singularity.
                    const double angle = .5 * pi * rule[i].x;
                    const double u = f.mixed ? std::sin(angle) : rule[i].x;
                    const double weight = f.mixed ? .5 * pi * std::cos(angle) : 1.;
                    const double theta = edges[band] + half * (u + 1.);
                    const double st = std::sin(theta);
                    const auto n = add(add({}, std::cos(theta), f.axis), st, direction);
                    const auto result = push(n, weight * half * rule[i].weight * st * pi / order);
                    if (!result) return std::unexpected(result.error());
                }
            }
        }
    if (maximum > 0 && squares > 0) {
        const double integral = sums[0].value / maximum;
        effective_fraction = std::min(1., integral * integral / (4 * pi * squares));
    }
    const Vec3 result{sums[0].value, sums[1].value, sums[2].value};
    if (!finite(result)) return std::unexpected(Error::numerical_range);
    return result;
}
} // namespace

std::expected<Integral, Error> angular(const Field& f, Surface options, std::size_t allowance,
                                       Work* work) noexcept {
    if (!tolerances(options.relative_tolerance, options.absolute_tolerance) ||
        options.max_order < 8 || options.max_order > 128 || !std::has_single_bit(options.max_order))
        return std::unexpected(Error::invalid_input);
    Vec3 previous{};
    std::size_t nodes = 0;
    unsigned stable = 0;
    std::optional<double> last_delta;
    const auto account = [&]() {
        if (work && last_delta)
            work->angular_delta = std::max(work->angular_delta.value_or(0.), *last_delta);
    };
    const bool localized = f.cara_velocity && 2 * magnitude(f.sphere) > options.max_order;
    for (unsigned order = 4; order <= options.max_order; order *= 2) {
        if (!localized && !f.mixed &&
            (f.transition > 0 ? 6 : 2) * order * order > allowance - nodes) {
            account();
            return std::unexpected(Error::work_limit);
        }
        double effective_fraction{};
        std::size_t spent{};
        const auto sample =
            sphere(f, order, effective_fraction, spent, allowance - nodes, localized);
        nodes += spent;
        if (work) work->nodes += spent;
        if (!sample) {
            account();
            return std::unexpected(sample.error());
        }
        const double integral = (*sample)[0];
        const double delta = std::abs(integral - previous[0]);
        if (order > 4) last_delta = delta;
        bool agrees = order > 4 &&
                      delta <= options.absolute_tolerance + options.relative_tolerance * integral;
        if (f.expansion || f.earlier) {
            const double middle_scale = std::sqrt(integral) * std::sqrt((*sample)[2]);
            agrees =
                agrees &&
                std::abs((*sample)[1] - previous[1]) <= options.relative_tolerance * middle_scale &&
                std::abs((*sample)[2] - previous[2]) <= options.relative_tolerance * (*sample)[2];
        }
        stable = agrees ? stable + 1 : 0;
        // Avoid accepting a coarse grid that missed the same localized flux twice.
        if (stable >= 2 && (localized ? order >= 32 : 2 * magnitude(f.sphere) <= order)) {
            account();
            bool unresolved = integral == 0.;
            if (unresolved && f.deterministic && f.origin == Vec3{}) {
                // n^T K n is nonnegative in every direction if the symmetric
                // part is PSD. An outward dilation has zero inward flux.
                auto symmetric = f.change;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < i; ++j)
                        symmetric[i][j] = symmetric[j][i] =
                            std::midpoint(f.change[i][j], f.change[j][i]);
                unresolved = !factor(symmetric, true);
            }
            if ((f.expansion || f.earlier) && integral == 0)
                return std::unexpected(Error::numerical_range);
            if (integral > 0 && !std::isnormal(integral)) {
                if (f.expansion || f.earlier) return std::unexpected(Error::numerical_range);
                if (work) work->underflow = true;
                return Integral{{0., delta, order, nodes, true}, {}};
            }
            if (work) work->underflow |= unresolved;
            return Integral{{integral, delta, order, nodes, unresolved, effective_fraction},
                            *sample};
        }
        previous = *sample;
    }
    account();
    return std::unexpected(Error::surface_convergence);
}

std::expected<double, Error> lebedev(const Field& peak) noexcept {
    // The 50-point Lebedev rule has four complete octahedral orbits.
    // Per-node weights solve the even sphere moments through degree ten.
    Sum total{};
    for (int i = -3; i <= 3; ++i)
        for (int j = -3; j <= 3; ++j)
            for (int k = -3; k <= 3; ++k) {
                const int squared = i * i + j * j + k * k;
                double weight{};
                switch (squared) {
                case 1:
                    weight = 4. / 315;
                    break;
                case 2:
                    weight = 64. / 2835;
                    break;
                case 3:
                    weight = 27. / 1280;
                    break;
                case 11:
                    weight = 14641. / 725760;
                    break;
                default:
                    continue;
                }
                const double n = std::sqrt(static_cast<double>(squared));
                const auto term = contribution(peak, {i / n, j / n, k / n});
                if (!term) return std::unexpected(term.error());
                total.push(weight * (*term)[0]);
            }
    return 4 * pi * total.value;
}
} // namespace conjkit::rates::detail
