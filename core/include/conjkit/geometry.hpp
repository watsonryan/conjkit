/**
 * @file geometry.hpp
 * @brief Reference frames, Cartesian states and covariance matrices in SI units.
 * @author Watson
 */
#pragma once

#include <array>
#include <variant>

namespace conjkit {

/// @brief Coordinate axes shared by native states and decoded products.
enum class ReferenceFrame {
    gcrf,     ///< Geocentric Celestial Reference Frame.
    eme2000,  ///< Mean equator and equinox of J2000.
    itrf,     ///< Terrestrial frame with unspecified realization.
    itrf2000, ///< ITRF 2000 realization.
    itrf2008, ///< ITRF 2008 realization.
    itrf2014, ///< ITRF 2014 realization.
    itrf2020  ///< ITRF 2020 realization.
};

/// @brief Three components in a right-handed Cartesian basis.
using Vec3 = std::array<double, 3>;

/// @brief A 3×3 matrix stored by row.
using Matrix3 = std::array<Vec3, 3>;

/// @brief A 6×6 matrix stored by row.
using Matrix6 = std::array<std::array<double, 6>, 6>;

/// @brief A 3×3 position covariance or cross-covariance matrix in m², stored by row.
using Covariance3 = Matrix3;

/// @brief State covariance in position then velocity order, with blocks in m², m²/s and m²/s².
using Covariance6 = Matrix6;

/// @brief The supplied Cartesian covariance, with no implied position-rate or rate blocks.
/// @details A six-state matrix with explicit zero blocks remains distinct from a position matrix.
using CartesianCovariance = std::variant<Covariance3, Covariance6>;

/// @brief Extract the three-dimensional marginal for local encounter geometry.
/// @param covariance Supplied position or full-state covariance.
/// @return The position block in square meters.
[[nodiscard]] constexpr Covariance3 position_block(const CartesianCovariance& covariance) noexcept {
    if (const auto* position = std::get_if<Covariance3>(&covariance)) return *position;
    const auto& state = std::get<Covariance6>(covariance);
    Covariance3 position{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            position[i][j] = state[i][j];
    return position;
}

/// @brief Position and velocity in a single frame at a common instant.
struct CartesianState {
    Vec3 position_m;   ///< Displacement from the declared origin in meters.
    Vec3 velocity_mps; ///< Rate of change of position in meters per second.
};

} // namespace conjkit
