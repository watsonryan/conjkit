/**
 * @file rates_math.hpp
 * @brief Cartesian operations, convergence checks and compensated sums for entry rates.
 * @author Watson
 */
#pragma once

#include <conjkit/rates.hpp>

#include <cmath>
#include <numbers>
#include <utility>

namespace conjkit::rates::detail {
/// @brief Circular constant in binary64.
inline constexpr double pi = std::numbers::pi;
/// @brief Natural log of two pi.
inline const double log_tau = std::log(2 * pi);

/**
 * @brief Compute a Cartesian inner product.
 * @param x First vector.
 * @param y Second vector.
 * @return Scalar product.
 */
inline double dot(Vec3 x, Vec3 y) noexcept {
    return std::fma(x[0], y[0], std::fma(x[1], y[1], x[2] * y[2]));
}

/**
 * @brief Measure a vector without explicit squaring.
 * @param x Three components.
 * @return Euclidean length.
 */
inline double norm(Vec3 x) noexcept {
    return std::hypot(x[0], x[1], x[2]);
}

/**
 * @brief Check three components.
 * @param x Vector or matrix row.
 * @return True for finite values.
 */
inline bool finite(Vec3 x) noexcept {
    return std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2]);
}

/**
 * @brief Check a full matrix.
 * @param a Three rows.
 * @return True for finite values.
 */
inline bool finite(const Covariance3& a) noexcept {
    return finite(a[0]) && finite(a[1]) && finite(a[2]);
}

/**
 * @brief Compute x plus a scaled y.
 * @param x Constant vector.
 * @param scale Multiplier.
 * @param y Direction vector.
 * @return Linear combination.
 */
inline Vec3 add(Vec3 x, double scale, Vec3 y) noexcept {
    for (int i = 0; i < 3; ++i)
        x[i] = std::fma(scale, y[i], x[i]);
    return x;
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
