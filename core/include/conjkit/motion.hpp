/**
 * @file motion.hpp
 * @brief Uniform motion errors for source stencils and screening intervals.
 * @author Watson
 */
#pragma once

#include <limits>
#include <optional>

namespace conjkit {
/// @brief Deterministic uniform norm bounds relative to an exact cubic centerline.
struct MotionBounds {
    double position_m{std::numeric_limits<double>::quiet_NaN()}; ///< Position error in meters.
    std::optional<double> derivative_m; ///< Error in dr/du in meters per normalized time unit.
};

} // namespace conjkit
