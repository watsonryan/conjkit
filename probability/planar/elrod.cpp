/**
 * @file elrod.cpp
 * @brief Evaluate paired conditional normal chords on second-kind Chebyshev nodes.
 * @author Watson
 */
#include <conjkit/elrod.hpp>
#include <conjkit/errors.hpp>
#include "core/numerics/compensated.hpp"
#include "normal_interval.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace conjkit::pc {
namespace {
using numerics::Wide;

/// @brief Cholesky entries and miss geometry expressed in standard deviations.
struct Conditional {
    double radial;     ///< Radius divided by conditional along-miss sigma.
    double transverse; ///< Radius divided by transverse sigma.
    double center;     ///< Nominal miss divided by conditional sigma.
    double slope;      ///< Conditional shift per unit standardized transverse coordinate.
};

/// @brief Integrate over positive and negative transverse coordinates together.
/// @param g Conditional Gaussian in miss-aligned coordinates.
/// @param n Even number of nodes.
/// @return Total integrated probability for this mesh.
double integrate(Conditional g, unsigned n) noexcept {
    const double step = std::numbers::pi / (n + 1.);
    double total = 0., compensation = 0.;
    for (unsigned i = 1; i <= n / 2; ++i) {
        // Use the angle from the center to resolve nodes near the narrow marginal peak.
        // The node index counts whole steps from the center, so the quotient is an integer.
        const double theta = (n / 2 - i + .5) * step; // NOLINT(bugprone-integer-division)
        const double side = std::cos(theta);
        const double z = g.transverse * std::sin(theta);
        if (z > normal::tail) continue;
        const double h = g.radial * side;
        const double left = std::abs(std::fma(-g.slope, z, g.center));
        const double right = std::abs(std::fma(g.slope, z, g.center));
        const double term =
            side * normal::density(z) * (normal::interval(left, h) + normal::interval(right, h));
        const double y = term - compensation, next = total + y;
        compensation = (next - total) - y;
        total = next;
    }
    return total * (step * g.transverse);
}

/// @brief Compute a scaled determinant retaining the rounding residual of each product.
/// @param p Covariance in the input frame.
/// @param scale Power of two used to normalize entries.
/// @return Dimensionless determinant.
Wide determinant(Plane p, double scale) noexcept {
    const Wide b = p.xy_m2 / scale;
    return Wide{p.xx_m2 / scale} * (p.yy_m2 / scale) - b * b;
}
} // namespace

/// @brief Form the reverse factor using the invariant determinant and refine the paired rule.
std::expected<ElrodEstimate, Error> elrod(Plane p, HardBodyRadius radius,
                                          ElrodOptions options) noexcept {
    const double radius_m = radius.meters;
    const auto [mx, my] = p.mean_m;
    const double floor = options.minimum_variance_m2;
    if (!std::isfinite(radius_m) || radius_m <= 0 || !std::isfinite(mx) || !std::isfinite(my) ||
        !std::isfinite(p.xx_m2) || !std::isfinite(p.xy_m2) || !std::isfinite(p.yy_m2) ||
        !options.valid())
        return std::unexpected(Error::invalid_input);
    const auto conditioned =
        condition(p, radius, Conditioning::elrod, options.covariance_policy, floor);
    if (!conditioned) return error_of(conditioned);
    p = conditioned->plane;
    const double scale = std::scalbn(1., std::ilogb(std::max(p.xx_m2, p.yy_m2)));
    const auto det = determinant(p, scale);
    const double miss = std::hypot(mx, my);
    if (!std::isfinite(miss)) return std::unexpected(Error::numerical_range);
    const auto direction =
        miss > 0 ? numerics::normalized({mx, my, 0.}, miss) : numerics::Row<3>{1., 0., 0.};
    const auto c = direction[0], s = direction[1];
    const Wide x = p.xx_m2 / scale, y = p.yy_m2 / scale, cross = p.xy_m2 / scale;
    const Wide across = s * s * x + c * c * y - 2. * s * c * cross;
    const Wide mixed = (c * c - s * s) * cross + s * c * (y - x);
    if (!(across.hi > 0)) return std::unexpected(Error::numerical_range);
    const double root = std::sqrt(scale);
    const double u11 = root * std::sqrt((det / across).hi), u22 = root * std::sqrt(across.hi);
    if (!(u11 > 0 && u22 > 0)) return std::unexpected(Error::numerical_range);
    const Conditional g{radius_m / u11, radius_m / u22, miss / u11, mixed.hi / std::sqrt(det.hi)};
    if (!std::isfinite(g.radial) || !std::isfinite(g.transverse) || !std::isfinite(g.center) ||
        !std::isfinite(g.slope))
        return std::unexpected(Error::numerical_range);
    unsigned n = options.paired_order();
    unsigned evaluations = 2 * ((n + 2) / 4);
    double prior = integrate(g, evaluations);
    const unsigned limit = options.max_order - options.max_order % 2;
    const double resolution = 4 * std::max(g.radial, g.transverse);
    for (;;) {
        double value = integrate(g, n);
        evaluations += n;
        const double delta = std::abs(value - prior);
        if (n >= resolution && delta <= 2e-13 * value) {
            if (!std::isfinite(value) || value < 0 || value > 1)
                return std::unexpected(Error::numerical_range);
            if (!std::isnormal(value)) return std::unexpected(Error::underflow);
            if (value == 1.) return std::unexpected(Error::saturation);
            return ElrodEstimate{value,
                                 p,
                                 conditioned->positive_definite,
                                 conditioned->remediated,
                                 n,
                                 evaluations,
                                 delta,
                                 options.order,
                                 {u11, g.slope * u11, u22},
                                 conditioned->audit};
        }
        if (n >= limit) return std::unexpected(Error::no_convergence);
        prior = value;
        // At the default repair floor the resolution test needs 40,000 nodes.
        // Reserve one resolved comparison before exhausting the final order.
        const unsigned middle = 2 * ((n + limit) / 4);
        n = n * 2 >= limit && n < resolution && middle >= resolution ? middle
                                                                     : std::min(n * 2, limit);
    }
}
} // namespace conjkit::pc
