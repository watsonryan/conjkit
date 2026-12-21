/**
 * @file pair_geometry.hpp
 * @brief Nominal relative motion and minimum center distance on normalized trajectories.
 * @author Watson
 */
#pragma once

#include <conjkit/trajectory.hpp>

#include <cstddef>
#include <optional>
#include <string_view>
#include <vector>

namespace conjkit::pair_screen {
/// @brief Source or numerical issue affecting one interval.
struct Gap {
    Instant begin{};         ///< First instant lacking classification.
    Instant end{};           ///< End of this interval.
    std::string_view reason; ///< Stable reason for retaining the interval.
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
