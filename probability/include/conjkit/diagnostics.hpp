/**
 * @file diagnostics.hpp
 * @brief Circular collision probability and the associated orbit and uncertainty geometry.
 * @author Watson
 */
#pragma once
#include <conjkit/encounter.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/radius.hpp>
#include <optional>

/// @brief Conjunction geometry at rectilinear closest approach.
namespace conjkit::diagnostics {
/// @brief Preserve the original projection or integration error domain.
using Failure = std::variant<encounter::Error, pc::Error>;

/// @brief Ellipse and state diagnostics with lengths in meters and angles in degrees.
/// @details Spectral condition numbers are positive infinity for singular input matrices.
struct Circle {
    encounter::Prepared geometry; ///< Original projection before any variance floor.
    pc::PrincipalEstimate
        principal;   ///< Probability, effective sigmas, integration and repair flags.
    double radius_m; ///< Combined hard-body radius.
    std::optional<double>
        clock_deg; ///< Major axis from the miss line, absent for zero miss or equal axes.
    std::optional<double> miss_sigma_m; ///< Distance to the one-sigma ellipse along a nonzero miss.
    Vec3 rtn_sigma_m; ///< Original combined deviations on primary radial, transverse and normal
                      ///< axes.
    double primary_condition;   ///< Spectral condition number of primary position covariance.
    double secondary_condition; ///< Spectral condition number of secondary position covariance.
    double combined_condition;  ///< Spectral condition number of relative position covariance.
    double projected_condition; ///< Spectral condition number in the original encounter plane.
    std::optional<double> phase_deg; ///< Angle between velocities, absent for a stationary object.
};

/// @brief Compute a disk and its diagnostics using one consistent dependence model.
/// @param primary Protected body, also defining the reference RTN axes.
/// @param secondary Secondary at the common epoch and in the common frame.
/// @param model Explicit independence or the inertial primary-secondary cross block.
/// @param limits Applicability limits for rectilinear projection.
/// @param radius Positive combined hard-body radius.
/// @param options Positive integration mode and optional projected variance floor.
/// @return Complete diagnostics or the original input, geometry or integration failure.
[[nodiscard]] std::expected<Circle, Failure> circle(const encounter::Object& primary,
                                                    const encounter::Object& secondary,
                                                    const encounter::Dependence& model,
                                                    encounter::Limits limits, HardBodyRadius radius,
                                                    pc::PrincipalOptions options = {}) noexcept;
} // namespace conjkit::diagnostics
