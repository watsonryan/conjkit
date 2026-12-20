/**
 * @file tracss.hpp
 * @brief Associate fleet minima with CSieve reference events and score their differences.
 * @author Watson
 */
#pragma once

#include "fleet_event.hpp"
#include <functional>
#include <istream>
#include <map>
#include <set>
#include <span>
#include <string>
#include <string_view>

namespace conjkit::case_io::tracss {
/// @brief All screened file paths for each TraCSS identifier with multiple ephemerides.
using AlternativeFiles = std::map<std::string, std::set<std::string, std::less<>>, std::less<>>;

/// @brief One association, missing reference or additional detection, valid during the callback.
/// @details Errors are actual minus reference unless named absolute or given by a norm. State
/// and covariance errors compare each object's own TCA samples, in reference object order.
/// Each available reference covariance is a 3×3 position matrix in m².
struct Row {
    const Event* reference{};               ///< Absent for an additional fleet detection.
    const Event* actual{};                  ///< Absent for a missed event.
    std::string_view conj_id;               ///< Reference conjunction identifier.
    std::array<bool, 2> reference_states{}; ///< True for complete Cartesian reference states.
    double dt_ms{};           ///< Signed TCA difference in milliseconds for matched events.
    double miss_error_m{};    ///< Signed center-distance difference in meters for matched events.
    double speed_error_mps{}; ///< Signed speed difference in m/s for matched events.
    std::array<std::optional<double>, 2> position_error_m{};    ///< Position error norm in meters.
    std::array<std::optional<double>, 2> velocity_error_mps{};  ///< Velocity error norm in m/s.
    std::array<std::optional<double>, 2> covariance_error_m2{}; ///< Position-block Frobenius norm.
    std::array<std::optional<double>, 2> covariance_relative_error{}; ///< Relative Frobenius norm.
    std::optional<double> pc_abs_error; ///< Absolute Pc difference if both are available.
    std::optional<double> pc_rel_error; ///< Relative error for positive reference probability.
    bool criteria_match{};              ///< Both directional flags agree for a matched event.
};

/// @brief Associate events one-to-one before comparing geometry, covariance or probabilities.
/// @param input Seekable CSieve results CSV, decompressed and positioned at the header.
/// @param events Fleet minima in matching inertial axes and time scale.
/// @param alternatives File identities including trajectories that produced no events.
/// @param tolerance_s Inclusive association window in seconds, at nanosecond resolution.
/// @param covariance_scale Reference covariance to m² factor, absent when units are unknown.
/// @param emit Receives reference rows in file order, followed by extras in fleet order.
void compare(std::istream& input, std::span<const Event> events,
             const AlternativeFiles& alternatives, double tolerance_s,
             std::optional<double> covariance_scale, const std::function<void(const Row&)>& emit);
} // namespace conjkit::case_io::tracss
