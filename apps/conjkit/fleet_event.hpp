/**
 * @file fleet_event.hpp
 * @brief Pairwise nominal minima exchanged by the fleet and TraCSS commands.
 * @author Watson
 */
#pragma once
#include <conjkit/geometry.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/time.hpp>
#include <optional>
#include <string>

namespace conjkit::case_io::tracss {
/// @brief One physical minimum with both directions of the screening test retained.
struct Event {
    std::array<std::string, 2> ids;   ///< Catalog designators, retained as strings.
    std::array<std::string, 2> files; ///< Paths relative to the ephemeris root.
    std::array<bool, 2> criteria{};   ///< Whether each primary's volume contains the other object.
    Instant tca{};            ///< Closest approach on the selected grid, rounded to the nearest ns.
    double miss_m{};          ///< Nominal center separation in meters.
    double speed_mps{};       ///< Relative speed in meters per second.
    std::optional<double> pc; ///< Local probability where eligible, including computed zero.
    std::string pc_reason;    ///< Diagnostic for absent estimates.
    std::array<CartesianState, 2> states{}; ///< Inertial states in SI at closest approach.
    std::array<std::optional<CartesianCovariance>, 2> covariances; ///< Position or state in SI.
    std::optional<double> combined_radius_m{}; ///< Sum of physical radii when both are known.
    std::optional<pc::CovarianceAudit> covariance_audit{}; ///< Variances used for local Pc.
};
} // namespace conjkit::case_io::tracss
