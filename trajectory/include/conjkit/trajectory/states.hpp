/**
 * @file states.hpp
 * @brief Cartesian state and covariance knots on independent TAI grids.
 * @author Watson
 */
#pragma once

#include <conjkit/geometry.hpp>
#include <conjkit/time.hpp>
#include <optional>
#include <string>
#include <vector>

namespace conjkit::trajectory {
/// @brief Inertial or terrestrial axes for both states and covariances.
using Frame = ReferenceFrame;

/// @brief Position interpolation on an original pair of state samples.
enum class Profile {
    unspecified, ///< No provider declaration or no source support.
    linear,      ///< Position chord. Its slope may differ from the measured velocities.
    cubic,       ///< Cubic Hermite using the two measured positions and velocities.
    unsupported, ///< No implemented stencil for the declaration.
    invalid      ///< Contradictory declarations invalidate the product.
};

/// @brief A propagated Cartesian state at an exact TAI epoch.
struct NativeSample {
    Instant epoch{};        ///< Nanoseconds since 1970-01-01 TAI.
    CartesianState state{}; ///< Position in meters and physical velocity in m/s.
};

/// @brief A Cartesian covariance knot on its own TAI grid.
struct NativeCovariance {
    Instant epoch{};                 ///< Nanoseconds since 1970-01-01 TAI.
    Frame frame{};                   ///< Common axes of all supplied components.
    CartesianCovariance matrix_si{}; ///< Position in m² or full state in m², m²/s and m²/s².
};

/// @brief One continuous arc, bounded by its first and last state samples.
struct NativeSegment {
    Frame frame{};     ///< Inertial axes for all state samples.
    Profile profile{}; ///< Linear, cubic Hermite or the request default if unspecified.
    std::vector<NativeSample> samples{};         ///< Strictly increasing state epochs.
    std::vector<NativeCovariance> covariances{}; ///< Independent covariance knots within the arc.
    std::optional<Instant> usable_start{}; ///< Inclusive start after any interpolation padding.
    std::optional<Instant> usable_stop{};  ///< Inclusive end before any interpolation padding.
};

/// @brief Owned trajectory in SI and TAI, including any realized maneuvers.
struct NativeProduct {
    std::string object_id{};               ///< Unique object name in the catalog.
    std::vector<NativeSegment> segments{}; ///< Ordered arcs with disjoint interiors.
    std::optional<Instant> created{};      ///< Product creation time, when known.
    std::string producer{};                ///< Originator of this revision, when known.
};
} // namespace conjkit::trajectory
