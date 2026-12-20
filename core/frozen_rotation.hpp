/**
 * @file frozen_rotation.hpp
 * @brief Rotate Cartesian uncertainty from instantaneous orbital axes.
 * @author Watson
 */
#pragma once

#include "encounter_arithmetic.hpp"
#include <conjkit/geometry.hpp>
#include <algorithm>
#include <limits>
#include <optional>
#include <type_traits>

namespace conjkit::encounter::detail {
/// @brief First local axis of a right-handed triad with orbit normal last.
enum class FrozenFrame {
    rsw, ///< Radial direction followed by transverse and orbit normal.
    tnw  ///< Velocity direction followed by in-plane normal and orbit normal.
};

/// @brief Construct the local-to-inertial rotation with compensated unit axes.
/// @param r Inertial position in meters.
/// @param v Inertial velocity in meters per second.
/// @param frame Use the radial axis for RSW (RTN) or velocity for TNW.
/// @param min_sine_squared Require a resolved angle between position and velocity.
/// @return Inertial rows of the rotation or no value for undefined axes.
inline std::optional<Matrix<3>> frozen_rotation(const Vec3& r, const Vec3& v, FrozenFrame frame,
                                                double min_sine_squared = 1.e-16) noexcept {
    const auto scale = [](const Vec3& x) {
        return std::max({std::abs(x[0]), std::abs(x[1]), std::abs(x[2])});
    };
    const double radius = scale(r), speed = scale(v);
    if (!(radius > 0. && speed > 0.)) return {};
    const auto radial = normalized({r[0], r[1], r[2]}, radius);
    const auto velocity = normalized({v[0], v[1], v[2]}, speed);
    const auto h = perpendicular(radial, velocity);
    if (!(inner(h, h).hi > min_sine_squared)) return {};
    const auto normal = normalized(h);
    const auto first = frame == FrozenFrame::rsw ? radial : velocity;
    const auto second = normalized(perpendicular(normal, first));
    Matrix<3> rotation{};
    for (unsigned i = 0; i < 3; ++i) {
        rotation[i] = {first[i], second[i], normal[i]};
        for (unsigned j = 0; j <= i; ++j) {
            const auto residual = inner(rotation[i], rotation[j]) - (i == j ? 1. : 0.);
            if (!(std::abs(residual.hi) <= 64 * std::numeric_limits<double>::epsilon())) return {};
        }
    }
    return rotation;
}

/// @brief Rotate a symmetric covariance under R or diag(R,R) for frozen velocity axes.
/// @tparam Scalar Keep both components for further projection, or round once to binary64.
/// @tparam N Three position coordinates or six state coordinates.
/// @param covariance Symmetric Cartesian matrix in frozen local axes.
/// @param rotation Local-to-inertial rotation from frozen_rotation().
/// @return Rotated covariance with exact stored symmetry or no value on overflow.
template <class Scalar = double, std::size_t N>
std::optional<std::array<std::array<Scalar, N>, N>>
frozen_covariance(const std::array<std::array<double, N>, N>& covariance,
                  const Matrix<3>& rotation) noexcept {
    static_assert(N == 3 || N == 6);
    std::array<std::array<Scalar, N>, N> result{};
    for (unsigned row = 0; row < N; row += 3)
        for (unsigned col = 0; col <= row; col += 3) {
            // R M Rᵀ = λI + R (M − λI) Rᵀ. Choosing λ closest to zero in the diagonal
            // range preserves scalar blocks exactly and keeps small anisotropies.
            const auto [low, high] = std::minmax(
                {covariance[row][col], covariance[row + 1][col + 1], covariance[row + 2][col + 2]});
            const double shift = std::clamp(0., low, high);
            Matrix<3> block{};
            for (unsigned i = 0; i < 3; ++i)
                for (unsigned j = 0; j < 3; ++j)
                    block[i][j] = Wide{covariance[row + i][col + j]} - (i == j ? shift : 0.);
            for (unsigned j = 0; j < 3; ++j) {
                Row<3> right{};
                for (unsigned k = 0; k < 3; ++k)
                    right[k] = inner(block[k], rotation[j]);
                // The velocity-position block can be nonsymmetric. Its transpose
                // belongs in the opposite block of the full matrix.
                for (unsigned i = row == col ? j : 0; i < 3; ++i) {
                    const Wide value = inner(rotation[i], right) + (i == j ? shift : 0.);
                    if (!std::isfinite(value.hi)) return {};
                    if constexpr (std::is_same_v<Scalar, Wide>)
                        result[row + i][col + j] = value;
                    else
                        result[row + i][col + j] = value.hi;
                    result[col + j][row + i] = result[row + i][col + j];
                }
            }
        }
    return result;
}
} // namespace conjkit::encounter::detail
