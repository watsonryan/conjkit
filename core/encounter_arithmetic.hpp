/**
 * @file encounter_arithmetic.hpp
 * @brief Compensated arithmetic for small, cancellation-prone encounter transformations.
 * @author Watson
 */
#pragma once
#include <array>
#include <cmath>
#include <cstddef>

/// @brief Internal pairs of binary64 components, independent of the platform long double.
namespace conjkit::encounter::detail {
/// @brief Rounded leading value and a small additive residual. The exponent range stays binary64.
struct Wide {
    double hi{}; ///< Leading component.
    double lo{}; ///< Residual component.
    /// @brief Initialize a scalar with an optional residual.
    /// @param leading Leading binary64 value.
    /// @param residual Correction to the leading value.
    constexpr Wide(double leading = 0., double residual = 0.) noexcept
        : hi(leading), lo(residual) {}
};

/// @brief Add two scalars and recover the error with the TwoSum transformation.
/// @param a First addend.
/// @param b Second addend.
/// @return Normalized pair where the arithmetic range allows it.
inline Wide two_sum(double a, double b) noexcept {
    const double s = a + b, v = s - a;
    return {s, (a - (s - v)) + (b - v)};
}
/// @brief Combine leading components and both residuals.
/// @param a Left operand.
/// @param b Right operand.
/// @return Compensated sum.
inline Wide operator+(Wide a, Wide b) noexcept {
    const auto s = two_sum(a.hi, b.hi);
    const auto t = two_sum(a.lo, b.lo);
    const auto u = two_sum(s.hi, s.lo + t.hi);
    return two_sum(u.hi, u.lo + t.lo);
}
/// @brief Change sign without rounding.
/// @param a Value to negate.
/// @return Negated pair.
inline Wide operator-(Wide a) noexcept {
    return {-a.hi, -a.lo};
}
/// @brief Subtract both components.
/// @param a Minuend.
/// @param b Subtrahend.
/// @return Compensated difference.
inline Wide operator-(Wide a, Wide b) noexcept {
    return a + (-b);
}
/// @brief Recover the leading product error with a single explicit fused operation.
/// @param a First factor.
/// @param b Second factor.
/// @return Compensated product.
inline Wide operator*(Wide a, Wide b) noexcept {
    const double p = a.hi * b.hi;
    return two_sum(p, std::fma(a.hi, b.hi, -p) + (a.hi * b.lo + a.lo * b.hi));
}
/// @brief Refine a rounded quotient using the residual of the original equation.
/// @param a Numerator.
/// @param b Nonzero denominator.
/// @return Compensated quotient.
inline Wide operator/(Wide a, Wide b) noexcept {
    const double q = a.hi / b.hi;
    return two_sum(q, (a - b * q).hi / b.hi);
}
/// @brief Correct a positive square root by one Newton step.
/// @param x Positive finite value.
/// @return Square root including the residual.
inline Wide root(Wide x) noexcept {
    const double y = std::sqrt(x.hi);
    return two_sum(y, (x - Wide{y} * y).hi / (2 * y));
}
/// @brief A small fixed vector used for a spatial direction or a factor row.
template <std::size_t N> using Row = std::array<Wide, N>;
/// @brief A small square matrix of compensated entries.
template <std::size_t N> using Matrix = std::array<Row<N>, N>;
/// @brief Scalar product in compensated arithmetic.
/// @tparam N Direction or factor dimension.
/// @param a First row.
/// @param b Second row.
/// @return Sum of products.
template <std::size_t N> Wide inner(const Row<N>& a, const Row<N>& b) noexcept {
    Wide sum{};
    for (std::size_t i = 0; i < N; ++i)
        sum = sum + a[i] * b[i];
    return sum;
}
/// @brief Right-handed spatial cross product.
/// @param a First direction.
/// @param b Second direction.
/// @return Unnormalized perpendicular.
inline Row<3> perpendicular(const Row<3>& a, const Row<3>& b) noexcept {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
/// @brief Normalize a nonzero vector after scaling to avoid overflow of its squared length.
/// @param x Vector whose norm and orientation have passed the input checks.
/// @param scale Positive approximation to the vector length.
/// @return Unit vector with compensated components.
inline Row<3> normalized(Row<3> x, double scale = 1.) noexcept {
    for (auto& v : x)
        v = v / scale;
    const Wide n = root(inner(x, x));
    for (auto& v : x)
        v = v / n;
    return x;
}
/// @brief Rotate two rows using one orthogonal transformation of determinant one.
/// @tparam N Number of elements in each row.
/// @param[in,out] x First row.
/// @param[in,out] y Second row.
/// @param c Cosine.
/// @param s Sine.
template <std::size_t N> void rotate(Row<N>& x, Row<N>& y, Wide c, Wide s) noexcept {
    for (std::size_t k = 0; k < N; ++k) {
        const auto t = c * x[k] + s * y[k];
        y[k] = c * y[k] - s * x[k];
        x[k] = t;
    }
}
} // namespace conjkit::encounter::detail
