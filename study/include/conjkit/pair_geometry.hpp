/**
 * @file pair_geometry.hpp
 * @brief Nominal relative motion and minimum center distance on normalized trajectories.
 * @author Watson
 */
#pragma once

#include <conjkit/trajectory.hpp>

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string_view>
#include <vector>

namespace conjkit::pair_screen {
/// @brief Why an interval, a time of closest approach or a local estimate is unavailable.
/// @details One value for each published identifier. Two components that fail for the same
/// cause share a value, so a caller decides on the cause and not on its origin.
enum class Reason : std::uint8_t {
    none, ///< Available. Its name is empty.
    // The source lacks usable support on the interval.
    outside_product,           ///< No source samples span the interval.
    gap,                       ///< Interior break between separate source blocks.
    outside_usable_window,     ///< The samples provide interpolation padding only.
    outside_validity,          ///< The caller's validity excludes the interval.
    unsupported_frame,         ///< A frame conversion would be required.
    unsupported_interpolation, ///< The declared source method has no supported stencil.
    spacing_limit,             ///< Original samples are farther apart than the limit.
    missing_covariance,        ///< No covariance samples bracket the time.
    invalid_covariance,        ///< A covariance is nonfinite, asymmetric or otherwise unusable.
    arithmetic_range,          ///< A nominal quantity or its bound left the binary64 range.
    // The screen or the search could not classify the interval.
    screening_fault,       ///< The contact test failed.
    unresolved_contact,    ///< Contact is neither established nor excluded.
    missing_motion_bounds, ///< Both sources are usable but the motion has no bound.
    work_limit,            ///< A depth, node or work limit interrupted the search.
    plateau,               ///< The range is constant over a nonzero interval.
    unresolved_extrema,    ///< Several extrema lie closer than the time resolution.
    invalid_input,         ///< A request or an input is nonfinite or out of its domain.
    // No single time of closest approach could be established.
    stale,                ///< The pair or its provenance does not match the ledger.
    missing_coverage,     ///< At least one interval of the visit lacks usable support.
    no_visit,             ///< Every candidate contact was excluded.
    unconfirmed,          ///< No candidate has a certified contact.
    multiple_visits,      ///< The pair has more than one retained visit.
    competing_extrema,    ///< The range trends do not isolate one minimum.
    unsupported_boundary, ///< A boundary lacks the evidence for a unique minimum.
    unproved_curvature,   ///< Strict convexity near the minimum was not established.
    time_range,           ///< The time scale cannot round the interval outward.
    // The request or the encounter model does not permit a local estimate.
    not_requested,         ///< No estimate was requested.
    unresolved_tca,        ///< The visit has no certified time of closest approach.
    missing_radius,        ///< A physical radius was not supplied.
    missing_dependence,    ///< Neither independence nor a cross-covariance was stated.
    window_boundary,       ///< The bracket of the minimum reaches the edge of the window.
    linear_interpolation,  ///< An interval without velocities cannot define a plane.
    trajectory_transition, ///< A discontinuity lies in the bracket of the minimum.
    outside_window,        ///< A covariance or the corrected time lies outside its support.
    numerical_range,       ///< A derived quantity or the result left the numerical range.
    invalid_method,        ///< The estimator is unknown or returned no usable outcome.
    // The encounter projection failed.
    invalid_limits,       ///< The encounter limits are inconsistent or nonfinite.
    invalid_state,        ///< A Cartesian state is nonfinite.
    frame_mismatch,       ///< The frames are unsupported or differ.
    epoch_mismatch,       ///< The objects refer to different instants.
    undefined_rtn,        ///< Radius or angular momentum cannot define the RTN axes.
    bad_covariance,       ///< A covariance has an invalid basis or is not positive definite.
    bad_joint_covariance, ///< The cross-covariance fails the joint check.
    slow_encounter,       ///< The relative speed is below the chosen minimum.
    // The plane integral failed.
    not_positive_definite, ///< The projected covariance has a nonpositive eigenvalue.
    ill_conditioned,       ///< The variance ratio of the projected covariance is too small.
    ambiguous_axes,        ///< The orientation of the principal square is unresolved.
    no_convergence,        ///< Quadrature exhausted its refinement budget.
    underflow,             ///< The mass vanished or fell below the normal range.
    saturation,            ///< The mass reached one without a supporting closed form.
    undefined_axis,        ///< A zero-miss square has no chosen orientation.
    covariance,            ///< The covariance is indefinite, singular or too ill-conditioned.
};

/// @brief Name a reason as it appears in a report.
/// @param reason Value to name.
/// @return Stable identifier with static storage, empty for Reason::none, or "unknown".
[[nodiscard]] constexpr std::string_view reason_name(Reason reason) noexcept {
    switch (reason) {
    case Reason::none:
        return "";
    case Reason::outside_product:
        return "outside_product";
    case Reason::gap:
        return "gap";
    case Reason::outside_usable_window:
        return "outside_usable_window";
    case Reason::outside_validity:
        return "outside_validity";
    case Reason::unsupported_frame:
        return "unsupported_frame";
    case Reason::unsupported_interpolation:
        return "unsupported_interpolation";
    case Reason::spacing_limit:
        return "spacing_limit";
    case Reason::missing_covariance:
        return "missing_covariance";
    case Reason::invalid_covariance:
        return "invalid_covariance";
    case Reason::arithmetic_range:
        return "arithmetic_range";
    case Reason::screening_fault:
        return "screening_fault";
    case Reason::unresolved_contact:
        return "unresolved_contact";
    case Reason::missing_motion_bounds:
        return "missing_motion_bounds";
    case Reason::work_limit:
        return "work_limit";
    case Reason::plateau:
        return "plateau";
    case Reason::unresolved_extrema:
        return "unresolved_extrema";
    case Reason::invalid_input:
        return "invalid_input";
    case Reason::stale:
        return "stale";
    case Reason::missing_coverage:
        return "missing_coverage";
    case Reason::no_visit:
        return "no_visit";
    case Reason::unconfirmed:
        return "unconfirmed";
    case Reason::multiple_visits:
        return "multiple_visits";
    case Reason::competing_extrema:
        return "competing_extrema";
    case Reason::unsupported_boundary:
        return "unsupported_boundary";
    case Reason::unproved_curvature:
        return "unproved_curvature";
    case Reason::time_range:
        return "time_range";
    case Reason::not_requested:
        return "not_requested";
    case Reason::unresolved_tca:
        return "unresolved_tca";
    case Reason::missing_radius:
        return "missing_radius";
    case Reason::missing_dependence:
        return "missing_dependence";
    case Reason::window_boundary:
        return "window_boundary";
    case Reason::linear_interpolation:
        return "linear_interpolation";
    case Reason::trajectory_transition:
        return "trajectory_transition";
    case Reason::outside_window:
        return "outside_window";
    case Reason::numerical_range:
        return "numerical_range";
    case Reason::invalid_method:
        return "invalid_method";
    case Reason::invalid_limits:
        return "invalid_limits";
    case Reason::invalid_state:
        return "invalid_state";
    case Reason::frame_mismatch:
        return "frame_mismatch";
    case Reason::epoch_mismatch:
        return "epoch_mismatch";
    case Reason::undefined_rtn:
        return "undefined_rtn";
    case Reason::bad_covariance:
        return "bad_covariance";
    case Reason::bad_joint_covariance:
        return "bad_joint_covariance";
    case Reason::slow_encounter:
        return "slow_encounter";
    case Reason::not_positive_definite:
        return "not_positive_definite";
    case Reason::ill_conditioned:
        return "ill_conditioned";
    case Reason::ambiguous_axes:
        return "ambiguous_axes";
    case Reason::no_convergence:
        return "no_convergence";
    case Reason::underflow:
        return "underflow";
    case Reason::saturation:
        return "saturation";
    case Reason::undefined_axis:
        return "undefined_axis";
    case Reason::covariance:
        return "covariance";
    }
    return "unknown";
}

/// @brief Read a reason back from its published name.
/// @param name Exact identifier, or an empty string for Reason::none.
/// @return The reason, or no value for any other text.
[[nodiscard]] constexpr std::optional<Reason> find_reason(std::string_view name) noexcept {
    // Reason::covariance is the last enumerator.
    for (int value = 0; value <= static_cast<int>(Reason::covariance); ++value)
        if (reason_name(static_cast<Reason>(value)) == name) return static_cast<Reason>(value);
    return {};
}

/// @brief Source or numerical issue affecting one interval.
struct Gap {
    Instant begin{}; ///< First instant lacking classification.
    Instant end{};   ///< End of this interval.
    Reason reason{}; ///< Why the interval is retained.
};

/// @brief Secondary minus primary on the original interpolation stencils at one instant.
struct Relative {
    Vec3 position_m{};         ///< Displacement in the common inertial axes, in meters.
    Vec3 velocity_mps{};       ///< Relative velocity along the interpolants, in m/s.
    std::optional<Vec3> rtn_m; ///< Displacement in the primary RTN axes, if they are defined.
};

/**
 * @brief Evaluate both tracks of one normalized interval at the same instant.
 * @details The states are subtracted before rounding, so a small separation between two
 * geocentric positions keeps its low bits.
 * @param primary Available arc of the reference object.
 * @param secondary Available arc of the other object on the same interval.
 * @param t Instant within that interval.
 * @return Relative motion, or no value when a component leaves the binary64 range.
 */
[[nodiscard]] std::optional<Relative>
relative(const trajectory::Arc& primary, const trajectory::Arc& secondary, Instant t) noexcept;

/// @brief One nominal minimum of center distance. The epoch is rounded only for display.
struct Minimum {
    Instant tca{};             ///< Nearest integer nanosecond.
    double miss_m{};           ///< Norm of secondary minus primary position in meters.
    double speed_mps{};        ///< Relative speed along the interpolants.
    Vec3 position_m{};         ///< Relative displacement in the input axes, in meters.
    Vec3 velocity_mps{};       ///< Relative velocity in meters per second.
    std::optional<Vec3> rtn_m; ///< Relative position in the primary RTN frame, if defined.
};

/// @brief Coverage of a normalized window and the smallest separation found on it.
struct Survey {
    std::vector<Gap> gaps;          ///< Unavailable or numerically unresolved spans, merged.
    std::size_t available{};        ///< Number of usable grid intervals.
    std::optional<Minimum> minimum; ///< Earliest smallest separation on the usable intervals.
};

/**
 * @brief Classify every interval and search each usable pair of arcs for its closest point.
 * @details The search tests both endpoints and every stationary point of the nominal
 * interpolants. It needs no screening radius, hard-body radius or covariance, and it
 * certifies neither a unique minimum nor motion inside a gap.
 * @param ledger One or two normalized tracks on a common window.
 * @return Gaps with their reasons and, for exactly two tracks, the best available minimum.
 */
[[nodiscard]] Survey survey(const trajectory::Ledger& ledger);
} // namespace conjkit::pair_screen
