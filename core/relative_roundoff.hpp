/**
 * @file relative_roundoff.hpp
 * @brief Signed sum residuals and outward-rounded bounds for relative trajectories.
 * @author Watson
 */
#pragma once
#include <cmath>
#include <limits>

namespace conjkit::relative_roundoff {
/// @brief Direction for rounding nonnegative error estimates upward.
constexpr double infinity = std::numeric_limits<double>::infinity();

/// @brief Signed low part of a finite binary64 sum by the error-free FastTwoSum transform.
/// @param a First operand.
/// @param b Second operand.
/// @param sum Rounded sum of the two operands.
/// @return Remainder satisfying a + b = sum + remainder in real arithmetic.
inline double residual(double a, double b, double sum) noexcept {
    return std::abs(a) >= std::abs(b) ? b - (sum - a) : a - (sum - b);
}

/// @brief Add two nonnegative upper bounds.
/// @param a First bound.
/// @param b Second bound.
/// @return Upper bound on the sum, propagating failed arithmetic.
inline double plus(double a, double b) noexcept {
    return a == 0. || b == 0. ? a + b : std::nextafter(a + b, infinity);
}

/// @brief Multiply two nonnegative upper bounds.
/// @param a First bound.
/// @param b Second bound.
/// @return Upper bound on the product, including underflow.
inline double times(double a, double b) noexcept {
    return a == 0. || b == 0. ? 0. : std::nextafter(a * b, infinity);
}

} // namespace conjkit::relative_roundoff
