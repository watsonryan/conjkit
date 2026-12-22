/**
 * @file rates_math.hpp
 * @brief Cartesian operations, convergence checks and compensated sums for entry rates.
 * @author Watson
 */
#pragma once

#include <conjkit/rates.hpp>
#include "core/numerics/vec3.hpp"

#include <cmath>
#include <numbers>
#include <utility>

namespace conjkit::rates::detail {
/// @brief Circular constant in binary64.
inline constexpr double pi = std::numbers::pi;
/// @brief Natural log of the binary64 value of two pi, rounded to binary64.
/// @details Written out, so the value is fixed at compile time on every platform and does
/// not depend on the rounding of a library logarithm.
inline constexpr double log_tau = 0x1.d67f1c864beb4p+0;

using numerics::add;
using numerics::dot;
using numerics::finite;
using numerics::norm;

/**
 * @brief Check a full matrix.
 * @param a Three rows.
 * @return True for finite values.
 */
inline bool finite(const Covariance3& a) noexcept {
    return finite(a[0]) && finite(a[1]) && finite(a[2]);
}

/**
 * @brief Transform a vector.
 * @param a Linear map.
 * @param x Input components.
 * @return Matrix-vector product.
 */
inline Vec3 apply_map(const Covariance3& a, Vec3 x) noexcept {
    return {dot(a[0], x), dot(a[1], x), dot(a[2], x)};
}

/**
 * @brief Transpose a matrix.
 * @param a Input rows.
 * @return Transposed matrix.
 */
inline Covariance3 transpose(Covariance3 a) noexcept {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < i; ++j)
            std::swap(a[i][j], a[j][i]);
    return a;
}

/**
 * @brief Multiply one map by another.
 * @param a Left matrix.
 * @param b Right matrix.
 * @return Matrix product.
 */
inline Covariance3 product(Covariance3 a, const Covariance3& b) noexcept {
    const auto columns = transpose(b);
    for (auto& row : a)
        row = apply_map(columns, row);
    return a;
}

/**
 * @brief Compute a matrix magnitude.
 * @param a Three matrix rows.
 * @return Frobenius norm.
 */
inline double magnitude(const Covariance3& a) noexcept {
    return std::hypot(norm(a[0]), norm(a[1]), norm(a[2]));
}

/// @brief Compensated scalar accumulation.
struct Sum {
    double value{};      ///< Accumulated terms.
    double correction{}; ///< Most recent rounding residual.

    /**
     * @brief Add a weighted term.
     * @param term Contribution to the integral.
     */
    void push(double term) noexcept {
        const double delta = term - correction;
        const double next = value + delta;
        correction = (next - value) - delta;
        value = next;
    }
};

/**
 * @brief Validate relative and absolute convergence settings.
 * @param relative Relative change fraction.
 * @param absolute Absolute change allowance.
 * @return True for finite, nonnegative tolerances with a meaningful relative term.
 */
inline bool tolerances(double relative, double absolute) noexcept {
    return relative > 0 && relative < 1 && std::isfinite(absolute) && absolute >= 0;
}
} // namespace conjkit::rates::detail
