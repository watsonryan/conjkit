/**
 * @file geometry.hpp
 * @brief Reference frames, Cartesian states and covariance matrices in SI units.
 * @author Watson
 */
#pragma once

#include <array>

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

/// @brief Position and velocity in a single frame at a common instant.
struct CartesianState {
    Vec3 position_m;   ///< Displacement from the declared origin in meters.
    Vec3 velocity_mps; ///< Rate of change of position in meters per second.
};

} // namespace conjkit
