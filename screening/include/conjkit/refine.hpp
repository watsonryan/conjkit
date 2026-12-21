/**
 * @file refine.hpp
 * @brief Bound contact intervals and stationary points of range along a cubic trajectory.
 * @author Watson
 */
#pragma once

#include <conjkit/screen.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string_view>

namespace conjkit::screen {

/// @brief Cubic Bézier trajectory for relative displacement in the fixed axes of the volume.
struct CubicSegment {
    std::array<Vec3, 4> control_m{}; ///< Ordered Bernstein control points in meters.
    double duration_s{}; ///< Positive duration in seconds from first to last control point.
};

/// @brief Hard bound on the internal stack depth and dyadic time subdivision.
inline constexpr unsigned max_refinement_depth = 48;

/// @brief Per-call accuracy request and upper bounds on work.
struct RefinementOptions {
    double tolerance_s{};        ///< Positive target width of an uncertain cell in seconds.
    unsigned max_depth{40};      ///< Maximum subdivisions along a path. Zero tests only the root.
    std::size_t max_nodes{4095}; ///< Maximum node evaluations, including the root.
};

/// @brief Classification over an entire closed interval in normalized time.
enum class Occupancy : std::uint8_t {
    unresolved, ///< The interval may contain contact.
    outside,    ///< Every point lies strictly outside.
    inside      ///< Every point lies inside or on the boundary.
};

/// @brief Sign of the rate of squared Euclidean distance on the closed cell.
enum class RangeTrend : std::uint8_t {
    possible_stationary, ///< Retain the interval for possible zero slope, including repeated roots.
    decreasing,          ///< Strictly negative derivative.
    increasing,          ///< Strictly positive derivative.
    plateau              ///< Relative displacement is constant throughout the segment.
};

/// @brief Reason a cell was emitted without further subdivision.
enum class StopReason : std::uint8_t {
    unprocessed,   ///< No classification available.
    certified,     ///< Both membership and trend are proved.
    tolerance,     ///< A possible root or contact remains at the requested temporal resolution.
    depth_limit,   ///< Further refinement would exceed the path depth.
    node_limit,    ///< Further refinement would exceed the work budget.
    capacity_limit ///< Further refinement would exceed the caller's output capacity.
};

/// @brief A closed dyadic subinterval. Adjacent cells share an endpoint.
struct Cell {
    double begin_fraction{}; ///< Exact lower time fraction of the full segment.
    double end_fraction{};   ///< Exact upper time fraction of the full segment.
    Window time_bounds_s{};  ///< Outer enclosure of the cell in seconds, for locating candidates.
    Occupancy occupancy{};   ///< Volume classification on the exact fractional interval.
    RangeTrend trend{};      ///< Sign of the squared range derivative over the exact interval.
    StopReason stop{};       ///< Why the cell is terminal.
};

/// @brief Coverage and work counts. Any uncertain cell remains a candidate.
struct Refinement {
    std::size_t used{};          ///< Number of output cells partitioning the entire segment.
    std::size_t nodes{};         ///< Number of tested cells, including subdivided cells.
    std::size_t unresolved{};    ///< Cells with uncertain occupancy or possible stationary range.
    std::size_t depth_limited{}; ///< Unresolved cells stopped by maximum depth.
    std::size_t node_limited{};  ///< Unresolved cells stopped by the work budget.
    std::size_t capacity_limited{}; ///< Unresolved cells stopped by output capacity.
};

/// @brief Failures invalidate the whole output buffer for this work unit.
enum class RefineError : std::uint8_t {
    invalid_motion,          ///< Invalid controls or duration.
    invalid_volume,          ///< Nonfinite or nonpositive dimension.
    invalid_options,         ///< Invalid tolerance, excessive depth or zero work budget.
    no_storage,              ///< The output could not hold even a single interval.
    unsupported_environment, ///< Missing round-to-nearest or gradual underflow.
    arithmetic_range         ///< A required enclosure exceeded the floating-point range.
};

/// @brief Name a refinement failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(RefineError error) noexcept {
    switch (error) {
    case RefineError::invalid_motion:
        return "invalid_motion";
    case RefineError::invalid_volume:
        return "invalid_volume";
    case RefineError::invalid_options:
        return "invalid_options";
    case RefineError::no_storage:
        return "no_storage";
    case RefineError::unsupported_environment:
        return "unsupported_environment";
    case RefineError::arithmetic_range:
        return "arithmetic_range";
    }
    return "unknown";
}

/**
 * @brief Partition the full closed interval by volume membership and range trend.
 * @param segment Exact cubic in meters and seconds, secondary minus primary.
 * @param volume Fixed centered shape and dimensions.
 * @param options Requested temporal resolution, maximum depth and node budget.
 * @param output Caller storage for the ordered cells. Ignore every entry on error.
 * @return Counts for a full partition, including all unresolved work, or a typed fault.
 * @note Always consider segment endpoints as closest-approach candidates. Stationary
 *       brackets can contain more than one extremum and need further analysis.
 */
[[nodiscard]] std::expected<Refinement, RefineError> refine(const CubicSegment& segment,
                                                            const Volume& volume,
                                                            RefinementOptions options,
                                                            std::span<Cell> output) noexcept;

} // namespace conjkit::screen
