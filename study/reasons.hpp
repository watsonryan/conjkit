/**
 * @file reasons.hpp
 * @brief Carry each source error into the reason that reports publish for it.
 * @author Watson
 */
#pragma once
#include <conjkit/encounter.hpp>
#include <conjkit/foster.hpp>
#include <conjkit/orbital_fleet.hpp>
#include <conjkit/pair_geometry.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/trajectory.hpp>

namespace conjkit::pair_screen::detail {
/// @brief Give the reason an interval lacks usable support.
/// @param status Support of one interval.
/// @return The matching reason, or Reason::none for usable support.
[[nodiscard]] constexpr Reason reason(trajectory::Status status) noexcept {
    switch (status) {
    case trajectory::Status::available:
        return Reason::none;
    case trajectory::Status::outside_product:
        return Reason::outside_product;
    case trajectory::Status::gap:
        return Reason::gap;
    case trajectory::Status::outside_usable_window:
        return Reason::outside_usable_window;
    case trajectory::Status::outside_validity:
        return Reason::outside_validity;
    case trajectory::Status::unsupported_frame:
        return Reason::unsupported_frame;
    case trajectory::Status::unsupported_interpolation:
        return Reason::unsupported_interpolation;
    case trajectory::Status::spacing_limit:
        return Reason::spacing_limit;
    case trajectory::Status::missing_covariance:
        return Reason::missing_covariance;
    case trajectory::Status::invalid_covariance:
        return Reason::invalid_covariance;
    case trajectory::Status::arithmetic_range:
        return Reason::arithmetic_range;
    }
    return Reason::invalid_input;
}

/// @brief Give the reason no single minimum was isolated in a visit.
/// @param issue Diagnosis of the visit.
/// @return The matching reason.
[[nodiscard]] constexpr Reason reason(orbital_fleet::MinimumIssue issue) noexcept {
    switch (issue) {
    case orbital_fleet::MinimumIssue::stale:
        return Reason::stale;
    case orbital_fleet::MinimumIssue::missing_coverage:
        return Reason::missing_coverage;
    case orbital_fleet::MinimumIssue::work_limit:
        return Reason::work_limit;
    case orbital_fleet::MinimumIssue::no_visit:
        return Reason::no_visit;
    case orbital_fleet::MinimumIssue::unconfirmed:
        return Reason::unconfirmed;
    case orbital_fleet::MinimumIssue::multiple_visits:
        return Reason::multiple_visits;
    case orbital_fleet::MinimumIssue::plateau:
        return Reason::plateau;
    case orbital_fleet::MinimumIssue::competing_extrema:
        return Reason::competing_extrema;
    case orbital_fleet::MinimumIssue::unsupported_boundary:
        return Reason::unsupported_boundary;
    case orbital_fleet::MinimumIssue::unproved_curvature:
        return Reason::unproved_curvature;
    case orbital_fleet::MinimumIssue::time_range:
        return Reason::time_range;
    }
    return Reason::invalid_input;
}

/// @brief Give the reason the encounter projection failed.
/// @param error Failure of the projection.
/// @return The matching reason.
[[nodiscard]] constexpr Reason reason(encounter::Error error) noexcept {
    switch (error) {
    case encounter::Error::invalid_limits:
        return Reason::invalid_limits;
    case encounter::Error::invalid_state:
        return Reason::invalid_state;
    case encounter::Error::frame_mismatch:
        return Reason::frame_mismatch;
    case encounter::Error::epoch_mismatch:
        return Reason::epoch_mismatch;
    case encounter::Error::undefined_rtn:
        return Reason::undefined_rtn;
    case encounter::Error::bad_covariance:
        return Reason::bad_covariance;
    case encounter::Error::bad_joint_covariance:
        return Reason::bad_joint_covariance;
    case encounter::Error::slow_encounter:
        return Reason::slow_encounter;
    case encounter::Error::outside_window:
        return Reason::outside_window;
    case encounter::Error::numerical_range:
        return Reason::numerical_range;
    case encounter::Error::missing_dependence:
        return Reason::missing_dependence;
    }
    return Reason::invalid_input;
}

/// @brief Give the reason a principal-axis integral failed.
/// @param error Failure of the integral.
/// @return The matching reason.
[[nodiscard]] constexpr Reason reason(pc::Error error) noexcept {
    switch (error) {
    case pc::Error::invalid_input:
        return Reason::invalid_input;
    case pc::Error::not_positive_definite:
        return Reason::not_positive_definite;
    case pc::Error::ill_conditioned:
        return Reason::ill_conditioned;
    case pc::Error::ambiguous_axes:
        return Reason::ambiguous_axes;
    case pc::Error::numerical_range:
        return Reason::numerical_range;
    case pc::Error::no_convergence:
        return Reason::no_convergence;
    case pc::Error::underflow:
        return Reason::underflow;
    case pc::Error::saturation:
        return Reason::saturation;
    }
    return Reason::invalid_input;
}

/// @brief Give the reason the Foster integral failed.
/// @param error Failure of the integral.
/// @return The matching reason.
[[nodiscard]] constexpr Reason reason(pc::FosterError error) noexcept {
    switch (error) {
    case pc::FosterError::invalid_input:
        return Reason::invalid_input;
    case pc::FosterError::undefined_axis:
        return Reason::undefined_axis;
    case pc::FosterError::covariance:
        return Reason::covariance;
    case pc::FosterError::numerical_range:
        return Reason::numerical_range;
    case pc::FosterError::no_convergence:
        return Reason::no_convergence;
    }
    return Reason::invalid_input;
}

} // namespace conjkit::pair_screen::detail
