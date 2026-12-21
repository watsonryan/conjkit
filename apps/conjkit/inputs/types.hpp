/**
 * @file types.hpp
 * @brief Describe trajectory sources, requested coverage and their normalized time grid.
 * @author Watson
 */
#pragma once
#include <conjkit/trajectory.hpp>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>

namespace conjkit::case_io::pair {
/// @brief File and physical properties of one object.
struct Object {
    std::filesystem::path ephemeris;     ///< Original source file.
    std::string id;                      ///< Caller label, or the original ID when omitted.
    std::optional<double> radius_m;      ///< Physical radius in meters.
    std::optional<ReferenceFrame> frame; ///< CSV axes or required OEM frame.
    std::optional<std::filesystem::path> covariance; ///< Associated covariance series.
};

/// @brief Optional analysis interval in the source time convention.
struct Window {
    /// @brief Requested lower time limit, empty for the start of the overlap.
    std::string start, stop; ///< UTC labels or shared elapsed seconds.
    bool require_full{};     ///< Fail if a requested boundary lacks support.
};

/// @brief Normalized pair owned by the application.
struct Inputs {
    trajectory::Ledger ledger; ///< Ordered common timeline with nominal motion bounds.
    bool relative;             ///< True for shared elapsed seconds, false for absolute TAI.
    bool full{true};           ///< Both requested bounds fall within the overlap.
    /// @brief First requested instant before clipping.
    std::optional<Instant> requested_start{}, requested_stop{}; ///< Requested time limits.
};

/// @brief List the dimensions of the original covariance samples.
/// @param track One normalized trajectory including all source records.
/// @return JSON array of supplied dimensions, empty if covariance is absent.
inline std::string_view covariance_dimensions(const trajectory::Track& track) {
    if (track.position_covariances) return track.state_covariances ? "[3,6]" : "[3]";
    return track.state_covariances ? "[6]" : "[]";
}
} // namespace conjkit::case_io::pair
