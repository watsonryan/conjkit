/**
 * @file vec3.hpp
 * @brief Three-vector primitives with one fixed order of operations for every domain.
 * @author Watson
 */
#pragma once

#include <conjkit/geometry.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

/// @brief Private numerical kernels shared by every domain and never installed.
namespace conjkit::numerics {
/// @brief Check that a Cartesian vector has no infinite or undefined component.
/// @param v Vector to test.
/// @return True if every component is finite.
[[nodiscard]] inline bool finite(const Vec3& v) noexcept {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

/// @brief Scalar product with every product fused into the running sum.
/// @param a First vector.
/// @param b Second vector in the same basis.
/// @return Sum of the three products, in the product of the supplied units.
[[nodiscard]] inline double dot(const Vec3& a, const Vec3& b) noexcept {
    return std::fma(a[0], b[0], std::fma(a[1], b[1], a[2] * b[2]));
}

/// @brief Euclidean length from a scaled sum of squares.
/// @details The standard library does not fix the rounding of a three-argument hypotenuse.
/// Scaling by a power of two preserves each significand and keeps the largest square in
/// [1, 4), so every platform performs the same rounded operations.
/// @param v Cartesian vector.
/// @return Length in the input units. An infinite or undefined largest component is returned.
[[nodiscard]] inline double norm(const Vec3& v) noexcept {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);
    const double largest = std::max({std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});
    if (largest == 0 || !std::isfinite(largest)) return largest;
    // Multiplying by an exact power of two rounds exactly as scalbn does. Build both
    // powers from the exponent field when they are normal numbers.
    const auto field = std::bit_cast<std::uint64_t>(largest) >> 52;
    if (field >= 1 && field <= 2045) {
        const double down = std::bit_cast<double>((2046 - field) << 52);
        const double x = v[0] * down, y = v[1] * down, z = v[2] * down;
        return std::sqrt((x * x + y * y) + z * z) * std::bit_cast<double>(field << 52);
    }
    const int exponent = std::ilogb(largest);
    const double x = std::scalbn(v[0], -exponent);
    const double y = std::scalbn(v[1], -exponent);
    const double z = std::scalbn(v[2], -exponent);
    return std::scalbn(std::sqrt((x * x + y * y) + z * z), exponent);
}

/// @brief Right-handed cross product.
/// @param a First vector.
/// @param b Second vector in the same basis.
/// @return Vector perpendicular to both, in the product of the supplied units.
[[nodiscard]] inline Vec3 cross(const Vec3& a, const Vec3& b) noexcept {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/// @brief Subtract corresponding components.
/// @param a First vector.
/// @param b Second vector in the same basis.
/// @return First vector minus the second.
[[nodiscard]] inline Vec3 difference(const Vec3& a, const Vec3& b) noexcept {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

/// @brief Add a scaled vector with each product fused into its sum.
/// @param x Starting vector.
/// @param scale Multiplier of the second vector.
/// @param y Vector to scale and add, in units consistent with x.
/// @return x + scale y.
[[nodiscard]] inline Vec3 add(Vec3 x, double scale, const Vec3& y) noexcept {
    for (int i = 0; i < 3; ++i)
        x[i] = std::fma(scale, y[i], x[i]);
    return x;
}
} // namespace conjkit::numerics
