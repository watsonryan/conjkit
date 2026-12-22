/**
 * @file remedy.hpp
 * @brief Select what to check for an unavailable result or a rejected field.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include <conjkit/pair_geometry.hpp>

#include <array>
#include <string_view>
#include <utility>

namespace conjkit::case_io {
/// @brief Choose the remedy for the reason a screen or an estimate is unavailable.
/// @details The switch names every reason, so a new one cannot compile without a decision.
/// @param reason Cause reported by a pair or fleet result.
/// @return The remedy for that cause, or Remedy::unspecified for the general checks.
[[nodiscard]] constexpr Remedy remedy_of(pair_screen::Reason reason) noexcept {
    using pair_screen::Reason;
    switch (reason) {
    // Covariance is missing, invalid or unusable at the encounter.
    case Reason::missing_covariance:
    case Reason::invalid_covariance:
    case Reason::bad_covariance:
    case Reason::bad_joint_covariance:
    case Reason::covariance:
        return Remedy::covariance;
    // The caller has not stated how the object errors depend on each other.
    case Reason::missing_dependence:
        return Remedy::dependence;
    // A physical radius is missing.
    case Reason::missing_radius:
        return Remedy::radii;
    // The samples are too sparse for their interpolation.
    case Reason::gap:
    case Reason::spacing_limit:
        return Remedy::spacing;
    // The frames differ or cannot be used.
    case Reason::unsupported_frame:
    case Reason::frame_mismatch:
        return Remedy::frame;
    // The relative motion is too slow for a straight-line encounter.
    case Reason::slow_encounter:
        return Remedy::slow_encounter;
    // A local estimate needs velocities at each state.
    case Reason::linear_interpolation:
        return Remedy::velocity;
    // The trajectories do not support the time in question.
    case Reason::outside_usable_window:
    case Reason::unsupported_boundary:
    case Reason::window_boundary:
    case Reason::outside_window:
        return Remedy::coverage;
    // No remedy is more specific than the general checks.
    case Reason::none:
    case Reason::outside_product:
    case Reason::outside_validity:
    case Reason::unsupported_interpolation:
    case Reason::arithmetic_range:
    case Reason::screening_fault:
    case Reason::unresolved_contact:
    case Reason::missing_motion_bounds:
    case Reason::work_limit:
    case Reason::plateau:
    case Reason::unresolved_extrema:
    case Reason::invalid_input:
    case Reason::stale:
    case Reason::missing_coverage:
    case Reason::no_visit:
    case Reason::unconfirmed:
    case Reason::multiple_visits:
    case Reason::competing_extrema:
    case Reason::unproved_curvature:
    case Reason::time_range:
    case Reason::not_requested:
    case Reason::unresolved_tca:
    case Reason::trajectory_transition:
    case Reason::numerical_range:
    case Reason::invalid_method:
    case Reason::invalid_limits:
    case Reason::invalid_state:
    case Reason::epoch_mismatch:
    case Reason::undefined_rtn:
    case Reason::not_positive_definite:
    case Reason::ill_conditioned:
    case Reason::ambiguous_axes:
    case Reason::no_convergence:
    case Reason::underflow:
    case Reason::saturation:
    case Reason::undefined_axis:
        return Remedy::unspecified;
    }
    return Remedy::unspecified;
}

/// @brief Choose the remedy for a field that the case reader rejects.
/// @param code Identifier of the field fault. A detail may follow it after a space.
/// @return The remedy for that fault, or Remedy::unspecified for any other text.
[[nodiscard]] constexpr Remedy remedy_of(std::string_view code) noexcept {
    constexpr std::array known{
        std::pair{std::string_view{"invalid_covariance"}, Remedy::covariance},
        std::pair{std::string_view{"asymmetric_covariance"}, Remedy::covariance},
        std::pair{std::string_view{"undersized_screen"}, Remedy::radii},
        std::pair{std::string_view{"frame_mismatch"}, Remedy::frame},
        std::pair{std::string_view{"invalid_window"}, Remedy::coverage},
    };
    const auto identifier = code.substr(0, code.find(' '));
    for (const auto& [name, remedy] : known)
        if (name == identifier) return remedy;
    return Remedy::unspecified;
}
} // namespace conjkit::case_io
