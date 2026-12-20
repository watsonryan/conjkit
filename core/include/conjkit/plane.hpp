/**
 * @file plane.hpp
 * @brief Relative position statistics in an encounter plane.
 * @author Watson
 */
#pragma once

#include <array>

/** @brief Projected encounter data and collision probability estimates. */
namespace conjkit::pc {

/**
 * @brief Mean and symmetric covariance in a common orthonormal encounter plane.
 *
 * The origin is a collision at zero separation. Both components use the same
 * epoch and basis. Covariance entries include any applicable correlation terms.
 */
struct Plane {
    std::array<double, 2> mean_m; ///< Relative position mean along the two axes in meters.
    double xx_m2;                 ///< First-axis variance in square meters.
    double xy_m2;                 ///< Cross covariance in square meters.
    double yy_m2;                 ///< Second-axis variance in square meters.
};

} // namespace conjkit::pc
