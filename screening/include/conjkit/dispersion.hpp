/**
 * @file dispersion.hpp
 * @brief Apply discrete impulses to a linear baseline and screen each execution against the fleet.
 * @author Watson
 */
#pragma once

#include <conjkit/rescreen.hpp>

/// @brief Nominal and off-nominal impulse cases for linear free drift.
namespace conjkit::dispersion {

/// @brief One candidate instantaneous change to the protected object's inertial velocity.
struct Candidate {
    std::uint64_t id;        ///< Nonzero scenario ID unique across candidates and deviations.
    screen::Window window_s; ///< Allowed closed ignition interval in seconds from plan origin.
    double ignition_s;       ///< Nominal ignition in seconds from plan origin.
    Vec3 delta_v_mps;        ///< Nominal inertial velocity increment in meters per second.
};

/// @brief A discrete execution case relative to one candidate.
struct Deviation {
    std::uint64_t id;           ///< Nonzero scenario ID unique across the whole study.
    std::uint64_t candidate_id; ///< Parent candidate ID.
    double ignition_s;          ///< Actual ignition in seconds from plan origin.
    Vec3 error_mps;             ///< Additive inertial impulse error in meters per second.
};

/// @brief Invalid structural request. No partial study is returned.
enum class Error {
    unsupported_environment, ///< Unsupported rounding mode or missing gradual underflow.
    protected_required,      ///< No selected primary in the original plan.
    no_candidates,           ///< Empty candidate inventory.
    invalid_id,              ///< Zero or repeated scenario ID.
    missing_candidate,       ///< Unknown parent candidate.
    invalid_window,          ///< Reversed, out-of-horizon or nonfinite window.
    invalid_ignition,        ///< Ignition outside its window or without both sides in the plan.
    invalid_impulse          ///< Nonfinite velocity increment, error or combined result.
};

/// @brief Input, underlying fleet or comparison failure.
using Failure = std::variant<Error, fleet::Error, rescreen::Error>;

/// @brief Reason the post-burn trajectory became unavailable.
enum class Break {
    missing_state,   ///< Missing pre-impulse or nominal post-impulse state.
    invalid_state,   ///< Nonfinite state in the source or refined trajectory.
    arithmetic_range ///< Nonfinite burn state or endpoint from drift evaluation.
};

/// @brief First post-impulse slab without a usable trajectory response.
struct Interruption {
    std::size_t slab; ///< First invalid slab on the shared split grid.
    Break reason;     ///< Why the response stops here.
};

/// @brief Generated replacement and its one-sided impulse evidence.
struct Path {
    std::uint64_t id;                          ///< Original scenario ID.
    std::optional<std::uint64_t> candidate_id; ///< Parent candidate for a deviation.
    screen::Window window_s; ///< Parent ignition limits in seconds from plan origin.
    double ignition_s;       ///< Applied ignition time in seconds from the same origin.
    Vec3 delta_v_mps;        ///< Rounded applied inertial velocity increment in meters per second.
    std::size_t edge;        ///< Ignition index in Study::comparison.edges_s.
    std::optional<CartesianState>
        before; ///< Left limit in meters and meters per second, if available.
    std::optional<CartesianState>
        after; ///< Right limit with impulse, if the first new slab is usable.
    std::optional<Interruption> failure;               ///< First interrupted update and reason.
    std::vector<std::optional<CartesianState>> states; ///< Rounded SI diagnostics or gaps.
    Vec3 delta_v_residual_mps{}; ///< Signed remainder of candidate plus deviation in m/s.
};

/// @brief Owned results for both the original and shared comparison grids.
struct Study {
    index::Result original_nominal;        ///< Original unsplit nominal records and counts.
    std::vector<std::size_t> source_slabs; ///< Original source index for each split slab.
    std::vector<Path> paths;               ///< All candidates then deviations, in caller order.
    rescreen::Result comparison; ///< Split nominal and all replacement screens over the full fleet.
};

/**
 * @brief Generate discrete impulse cases and screen them against every supplied secondary.
 * @param plan Single-primary linear baseline in common inertial axes, in meters and seconds.
 *             The protected track must exclude the impulse under study.
 * @param candidates Complete list of base impulses with allowed timing windows.
 * @param deviations Explicit timing and impulse errors referencing these candidates.
 * @return Full study or a structural failure. Inspect each path for interrupted response.
 * @pre Use stable strict binary64 arithmetic, immutable input and the same origin for all epochs.
 * @note The split comparison uses bounded relative displacement from the original source
 *       states. Rounded absolute Path states are diagnostics. Inconclusive rows are retained.
 * @note Each case models one impulse and free drift. A screen cannot authorize a maneuver.
 */
[[nodiscard]] std::expected<Study, Failure> scan(const fleet::Plan& plan,
                                                 std::span<const Candidate> candidates,
                                                 std::span<const Deviation> deviations);
} // namespace conjkit::dispersion
