/**
 * @file schedule.hpp
 * @brief Screen uncertain cubic motion against volumes that change size and orientation.
 * @author Watson
 */
#pragma once

#include <conjkit/contracts.hpp>
#include <conjkit/motion.hpp>
#include <conjkit/refine.hpp>

#include <string_view>
#include <vector>

/// @brief Continuous screening of one pair on a shared TAI grid.
namespace conjkit::schedule {

/// @brief Uniform motion error over the original normalized interval.
using ErrorBounds = MotionBounds;

/// @brief One relative position cubic over normalized time u in [0,1].
struct Motion {
    std::array<Vec3, 4> control_m; ///< Secondary minus primary cubic Bernstein controls in meters.
    ErrorBounds error; ///< All interpolation, model and control errors over this entire slab.
};

/// @brief Scalar-first quaternion rotating inertial vectors into screening axes.
using Quaternion = std::array<double, 4>;

/// @brief Centered shape with affine lengths and normalized linear quaternion interpolation.
struct Sweep {
    screen::Volume first; ///< Initial shape and radius, semi-axes or half-widths in meters.
    screen::Volume last;  ///< Final dimensions in meters for the same shape.
    Quaternion begin_frame{1, 0, 0, 0}; ///< Initial rotation, scalar first.
    Quaternion end_frame{1, 0, 0, 0};   ///< Final rotation with caller-selected interpolation sign.
    double dimension_error_m{};         ///< Maximum absolute error of any length in meters.
    double rotation_error_rad{}; ///< Maximum angle error relative to the interpolated frame in
                                 ///< radians.
};

/// @brief Independent one-sided models for a closed grid interval.
struct Slab {
    std::optional<Motion> motion; ///< Unavailable when relative trajectory coverage is missing.
    std::optional<Sweep> volume;  ///< Unavailable when the local screening profile is missing.
    bool impulse_at_start{};      ///< Preserve both supplied limits at a velocity discontinuity.
};

/// @brief Structural errors that invalidate a whole request or an error bound.
enum class Error {
    invalid_grid,           ///< Empty, unordered or inconsistent time grid.
    invalid_options,        ///< Invalid time tolerance or work budget.
    invalid_bounds,         ///< Invalid duration or negative or nonfinite uncertainty data.
    arithmetic_range,       ///< Error bounds exceed binary64 range.
    unsupported_environment ///< Floating-point prerequisites are unavailable.
};

/// @brief Name a schedule failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_grid:
        return "invalid_grid";
    case Error::invalid_options:
        return "invalid_options";
    case Error::invalid_bounds:
        return "invalid_bounds";
    case Error::arithmetic_range:
        return "arithmetic_range";
    case Error::unsupported_environment:
        return "unsupported_environment";
    }
    return "unknown";
}

/**
 * @brief Bound the error of a two-endpoint cubic Hermite position interpolant.
 * @param duration_upper_s Positive upper bound on slab length in seconds.
 * @param fourth_derivative_mps4 Bound on the norm of the fourth time derivative in m/s^4.
 * @param endpoint_position_m Position error bound at either endpoint in meters.
 * @param endpoint_velocity_mps Velocity error bound at either endpoint in meters per second.
 * @param control_roundoff_m Additional error bound for each supplied cubic control in meters.
 * @return Uniform norm bounds for position and normalized derivative or a typed error.
 * @pre The true relative motion has four continuous derivatives on this closed slab.
 */
[[nodiscard]] std::expected<ErrorBounds, Error>
hermite_error(double duration_upper_s, double fourth_derivative_mps4, double endpoint_position_m,
              double endpoint_velocity_mps, double control_roundoff_m) noexcept;

/// @brief Coverage of one independent slab.
enum class Status {
    missing_both,     ///< No trajectory or shape.
    missing_motion,   ///< Missing relative trajectory.
    missing_volume,   ///< Missing volume model.
    invalid_motion,   ///< Invalid cubic controls or error bounds.
    invalid_volume,   ///< Incompatible shapes or invalid rotation, lengths or error bounds.
    arithmetic_range, ///< An interval operation exceeded representable range.
    analyzed          ///< Complete partition available, possibly with unresolved cells.
};

/// @brief Reason subdivision stopped on a particular cell.
enum class Stop {
    certified,          ///< Uniform occupancy and range trend proved.
    tolerance,          ///< Requested maximum uncertain duration reached.
    missing_derivative, ///< Contact classified but derivative uncertainty unspecified.
    depth_limit,        ///< Uncertain cell reached the allowed subdivision depth.
    node_limit,         ///< Remaining evaluations reserved for pending siblings.
    excluded            ///< Outside by full control hull. Trend uses the unsubdivided hull.
};

/// @brief One exact dyadic part of an analyzed slab.
struct Cell {
    std::size_t slab;            ///< Index of the lower grid boundary.
    double begin_fraction;       ///< Inclusive lower normalized fraction.
    double end_fraction;         ///< Inclusive upper normalized fraction.
    screen::Occupancy occupancy; ///< Uniform contact test or unresolved geometry.
    screen::RangeTrend trend;    ///< Sign of the squared range derivative or possible stationarity.
    Stop stop;                   ///< Reason for emitting this cell.
};

/// @brief Strict separation of a relative cubic's complete control hull from a swept volume.
struct Exclusion {
    unsigned axis;           ///< Separating inertial component, zero through two.
    bool negative;           ///< Negate the relative coordinate before taking its lower bound.
    double position_error_m; ///< Total uniform norm error enlarged into the hull.
    double lower_m;          ///< Outward lower bound on the signed coordinate after enlargement.
    double radius_m; ///< Upper bound on support in every direction including size uncertainty.
    double margin_m; ///< Strictly positive lower bound on separation over this closed slab.
};

/// @brief Work record for one requested slab.
struct Partition {
    Status status{};          ///< Analysis status or reason for unavailable coverage.
    std::size_t first_cell{}; ///< Index in the shared cell list.
    std::size_t count{};      ///< Number of cells, zero on unavailable coverage.
    std::size_t nodes{};      ///< Evaluated nodes including discarded work on arithmetic faults.
    std::optional<Exclusion> exclusion{}; ///< Present only for a proved indexed rejection.
};

/// @brief Both one-sided closest-approach candidates at one grid boundary.
struct Boundary {
    Instant time; ///< TAI timestamp of the shared edge.
    bool impulse; ///< True if the next slab starts with a declared impulse.
    std::optional<screen::Occupancy>
        before; ///< Left limit, absent for missing or out-of-domain data.
    std::optional<screen::Occupancy>
        after; ///< Right limit, absent for missing or out-of-domain data.
    std::optional<std::size_t>
        owner; ///< Earliest incident slab with possible or confirmed contact.
};

/// @brief Connected group of retained cells, potentially enclosing several contacts.
struct Visit {
    std::size_t first_cell; ///< Inclusive start in Study::cells.
    std::size_t end_cell;   ///< Exclusive end in Study::cells.
    bool confirmed;         ///< At least one time is proved inside or on the boundary.
};

/// @brief Contiguous stationary candidates in one slab, including flat intervals.
struct Stationary {
    std::size_t first_cell; ///< Inclusive start in Study::cells.
    std::size_t end_cell;   ///< Exclusive end in Study::cells.
};

/// @brief Owned result with every input slab accounted for.
struct Study {
    std::vector<Partition> slabs;     ///< Per-slab work or missing coverage.
    std::vector<Boundary> boundaries; ///< Every grid instant in order, with one owner per contact.
    std::vector<Cell> cells;          ///< Complete ordered partitions of all analyzed slabs.
    std::vector<Visit> visits;        ///< All connected candidates in chronological order.
    std::vector<Stationary>
        stationary;                  ///< Interior range candidates in addition to grid boundaries.
    std::size_t unavailable{};       ///< Slabs lacking a usable partition.
    std::size_t uncertain_contact{}; ///< Cells with unresolved geometric membership.
    std::size_t
        uncertain_trend{}; ///< Cells that may contain an isolated or repeated stationary point.
    std::size_t limited{}; ///< Cells stopped by node or depth limits.

    /// @brief Apply the contact predicate to all possible range extrema and grid endpoints.
    /// @return True for unavailable coverage or possible contact at a closest approach.
    /// @note An any-time contact can occur between closest approaches and remains in visits.
    [[nodiscard]] bool retain_at_tca() const noexcept;
};

/**
 * @brief Screen each slab and reconcile retained candidates across shared closed boundaries.
 * @param edges Strictly increasing TAI instants with one more entry than the number of slabs.
 * @param inputs Relative motion and shape models over consecutive closed grid intervals.
 * @param options Maximum uncertain time in seconds and depth and node limits per slab.
 * @return Full study or a structural failure. Inspect every unavailable or unresolved interval.
 * @pre Use a stable strict IEEE binary64 environment and immutable inputs throughout the call.
 * @note Candidates are conditional on the supplied enclosures. No physical clearance is inferred.
 */
[[nodiscard]] std::expected<Study, Error> scan(std::span<const Instant> edges,
                                               std::span<const Slab> inputs,
                                               screen::RefinementOptions options);

/**
 * @brief Apply a complete control-hull test before refining a sequence of closed slabs.
 * @param edges Strictly increasing TAI edges.
 * @param inputs Relative trajectories and time-varying volumes, including gaps.
 * @param options Accuracy request and per-slab work limits for surviving trajectories.
 * @return Slab classifications, retained cells and an exclusion certificate per pruned slab.
 * @note Pruned slabs retain one outside cell and both endpoints. Range stationarity there
 *       remains unknown. Use scan when stationary times outside the volume matter.
 * @pre The same arithmetic environment and model assumptions as scan.
 */
[[nodiscard]] std::expected<Study, Error> scan_indexed(std::span<const Instant> edges,
                                                       std::span<const Slab> inputs,
                                                       screen::RefinementOptions options);
} // namespace conjkit::schedule
