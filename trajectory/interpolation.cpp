/**
 * @file interpolation.cpp
 * @brief Bound rounding in restricted linear and cubic Bernstein controls.
 * @author Watson
 */
#include "normalization.hpp"
#include "core/numerics/relative_roundoff.hpp"

namespace conjkit::trajectory::detail {
using relative_roundoff::infinity;
using relative_roundoff::plus;
using relative_roundoff::times;
/// @brief Compute an ordered TAI difference without overflowing signed arithmetic.
/// @param a Earlier epoch.
/// @param b Later epoch.
/// @return Exact elapsed nanoseconds.
std::uint64_t elapsed(Instant a, Instant b) noexcept {
    return static_cast<std::uint64_t>(b.tai_ns) - static_cast<std::uint64_t>(a.tai_ns);
}

/// @brief A rounded central value and an outward upper bound on its absolute error.
struct Bound {
    double v{}; ///< Rounded central value.
    double e{}; ///< Radius about that value.
};

/// @brief Cover rounding of a nonzero product or quotient, including underflow.
/// @param x Rounded result.
/// @return Upper adjacent spacing, or infinity on overflow.
double spacing(double x) noexcept {
    return std::isfinite(x) ? std::nextafter(std::abs(x), infinity) - std::abs(x) : infinity;
}

/// @brief Divide exactly representable nonnegative integers with one outward rounding allowance.
/// @param n Numerator below or equal to 2^53.
/// @param d Positive denominator below or equal to 2^53.
/// @return Rounded quotient and its absolute error.
Bound ratio(std::uint64_t n, std::uint64_t d) noexcept {
    const double value = static_cast<double>(n) / static_cast<double>(d);
    return {value, n == 0 || n == d ? 0. : spacing(value)};
}

/// @brief Accumulate an affine sum with the exact residual of its binary64 central values.
/// @param a First operand.
/// @param b Second operand.
/// @return Enclosed sum.
Bound add(Bound a, Bound b) noexcept {
    const double sum = a.v + b.v;
    const double residue = relative_roundoff::residual(a.v, b.v, sum);
    return {sum, plus(plus(a.e, b.e), std::abs(residue))};
}

/// @brief Reverse the central sign without changing a radius.
/// @param a Operand.
/// @return Reflected enclosure.
Bound negative(Bound a) noexcept {
    return {-a.v, a.e};
}

/// @brief Enclose a product including both first-order uncertainties and their product.
/// @param a First operand.
/// @param b Second operand.
/// @return Enclosed product.
Bound multiply(Bound a, Bound b) noexcept {
    const double value = a.v * b.v;
    const double err = plus(times(std::abs(a.v), b.e), times(std::abs(b.v), a.e));
    return {value, plus(plus(err, times(a.e, b.e)), a.v == 0. || b.v == 0. ? 0. : spacing(value))};
}

/// @brief One stage of de Casteljau interpolation with exact endpoint selection.
/// @param a Left ordinate.
/// @param b Right ordinate.
/// @param t Enclosed time fraction in the original source bracket.
/// @return Enclosed interpolated ordinate.
Bound blend(Bound a, Bound b, Bound t) noexcept {
    if (t.e == 0. && t.v == 0.) return a;
    if (t.e == 0. && t.v == 1.) return b;
    return add(a, multiply(t, add(b, negative(a))));
}

/// @brief Restrict a scalar cubic using its symmetric multiaffine blossom.
/// @param p Original scalar Bernstein coefficients.
/// @param a Fraction of the lower endpoint.
/// @param b Fraction of the upper endpoint.
/// @param index Desired restricted control, from zero through three.
/// @return Blossom with 3-index copies of a and index copies of b.
Bound restrict_control(std::array<Bound, 4> p, Bound a, Bound b, unsigned index) noexcept {
    for (unsigned level = 0; level < 3; ++level)
        for (unsigned j = 0; j < 3 - level; ++j)
            p[j] = blend(p[j], p[j + 1], level < index ? b : a);
    return p[0];
}

/// @brief Construct and restrict each axis, preserving source error and derivative units.
/// @param[in,out] arc Original support with selected profile and destination controls.
/// @param lo Lower grid edge.
/// @param hi Upper grid edge.
/// @param error Caller-supplied bounds over the entire source pair, if known.
/// @return False when binary64 cannot represent the controls or their arithmetic evidence.
bool controls(Arc& arc, Instant lo, Instant hi, const std::optional<MotionBounds>& error) noexcept {
    const auto& support = arc.state;
    const auto duration = elapsed(support.begin, support.end);
    if (duration > (std::uint64_t{1} << 53)) return false;
    const auto a = ratio(elapsed(support.begin, lo), duration);
    const auto b = ratio(elapsed(support.begin, hi), duration);
    const auto& left = support.samples[0];
    const auto& right = support.samples[1];
    const Bound third = ratio(duration, 3'000'000'000);
    std::array<double, 4> radii{};
    for (unsigned j = 0; j < 3; ++j) {
        std::array<Bound, 4> p{};
        p[0] = {left.position_m[j]};
        p[3] = {right.position_m[j]};
        if (arc.profile == Profile::linear) {
            p[1] = blend(p[0], p[3], ratio(1, 3));
            p[2] = blend(p[3], p[0], ratio(1, 3));
        } else {
            p[1] = add(p[0], multiply(third, {left.velocity_mps[j]}));
            p[2] = add(p[3], multiply(third, {-right.velocity_mps[j]}));
        }
        for (unsigned k = 0; k < 4; ++k) {
            const auto q = restrict_control(p, a, b, k);
            if (!std::isfinite(q.v) || !std::isfinite(q.e)) return false;
            arc.control_m[k][j] = q.v;
            radii[k] = plus(radii[k], q.e);
        }
    }
    // Bound each Euclidean error by its 1-norm. Bernstein basis weights
    // are nonnegative and sum to one on the entire restricted interval.
    const double c = *std::max_element(radii.begin(), radii.end());
    if (!std::isfinite(c)) return false;
    arc.control_roundoff_m = c;
    if (error) {
        MotionBounds bound{plus(error->position_m, c), {}};
        if (error->derivative_m) {
            // Differencing adjacent controls contributes at most 3*(c+c).
            const auto fraction = ratio(elapsed(lo, hi), duration);
            bound.derivative_m =
                plus(times(*error->derivative_m, plus(fraction.v, fraction.e)), times(6., c));
        }
        if (!std::isfinite(bound.position_m) || !std::isfinite(bound.derivative_m.value_or(0.)))
            return false;
        arc.error = bound;
    }
    return true;
}

} // namespace conjkit::trajectory::detail
