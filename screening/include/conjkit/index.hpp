/**
 * @file index.hpp
 * @brief Screen a fleet of linear or bounded cubic trajectories using sweep and prune.
 * @author Watson
 */
#pragma once

#include <conjkit/fleet.hpp>
#include <conjkit/schedule.hpp>
#include <vector>

/// @brief Spatial bounds for excluding separated pairs before refinement.
namespace conjkit::index {
/// @brief Complete pair-slab accounting for one successful query.
struct Coverage {
    std::size_t total{};      ///< All requested pair-slabs, including gaps.
    std::size_t pruned{};     ///< Pair-slabs excluded by strictly separated swept bounds.
    std::size_t tested{};     ///< Pair-slabs submitted to linear or cubic classification.
    std::size_t outside{};    ///< All outside rows, including pruned rows.
    std::size_t hits{};       ///< Established contacts.
    std::size_t unresolved{}; ///< Inconclusive contact tests.
    std::size_t missing{};    ///< Rows with missing state data.
    std::size_t faults{};     ///< Kernel failures.
};

/// @brief Complete result in slab order with deterministic within-slab traversal.
struct Result {
    Coverage coverage; ///< Counts over the full requested inventory.
    std::vector<fleet::Record>
        candidates; ///< Every non-outside row with original pair orientation.
};

/**
 * @brief Screen all unordered pairs or the selected primary against the catalog.
 * @param plan Immutable fleet snapshot in common inertial axes, meters and seconds.
 * @return Complete retained records and counts, or a structural fleet error.
 * @throws std::bad_alloc If host storage is exhausted.
 * @throws std::length_error If a required vector exceeds its maximum size.
 * @pre Use strict binary64 arithmetic and a stable floating-point environment.
 */
[[nodiscard]] std::expected<Result, fleet::Error> scan(const fleet::Plan& plan);

/// @brief One object's cubic trajectory over a closed slab with independently justified bounds.
struct Cubic {
    std::array<Vec3, 4> control_m{}; ///< Absolute inertial Bernstein controls in meters.
    schedule::ErrorBounds error{}; ///< Uniform position and optional normalized derivative bounds.
    bool impulse_at_start{};       ///< True for a one-sided trajectory starting with an impulse.
};

/// @brief One cubic or explicit gap for every interval of the shared grid.
struct BoundedTrack {
    std::uint64_t id;                           ///< Unique nonzero object identifier.
    std::span<const std::optional<Cubic>> arcs; ///< Absolute trajectories in a common frame.
};

/// @brief Fleet of bounded cubics and a fixed screening volume.
struct BoundedPlan {
    std::span<const Instant> edges;       ///< Strictly increasing TAI boundaries.
    std::span<const BoundedTrack> tracks; ///< Stable catalog of independent one-sided segments.
    screen::Volume volume;                ///< Common fixed-axis shape in meters.
    std::optional<std::uint64_t> protected_id; ///< Selected primary or all unordered pairs.
};

/// @brief Evidence for one retained pair and closed interval of the bounded fleet.
struct BoundedRecord {
    std::uint64_t primary;   ///< Protected or first object.
    std::uint64_t secondary; ///< Other object.
    std::size_t slab;        ///< Original grid interval.
    fleet::Status status;    ///< Gap, fault, unresolved or confirmed encounter.
    schedule::Study detail;  ///< Complete single-slab refinement, with local slab index zero.
};

/// @brief Counts for all pair-slabs and records for every pair-slab without proven separation.
struct BoundedResult {
    Coverage coverage{}; ///< Counts include both hull exclusions and refined classifications.
    std::vector<BoundedRecord> candidates; ///< Every outcome except proven separation.
};

/// @brief Invalid catalog, invalid controls or unsupported numerical environment.
using BoundedFailure = std::variant<fleet::Error, schedule::Error>;

/**
 * @brief Enclose full cubic paths before refining every surviving pair with schedule::scan.
 * @param plan Common TAI edges, absolute cubics and fixed shape.
 * @param options Per-pair and per-slab schedule refinement controls.
 * @return Full comparison or a structural failure. Inspect missing, fault and unresolved rows.
 * @pre All trajectory and control construction errors are included in each supplied bound.
 * @pre Immutable inputs use one inertial frame and a stable, nontrapping strict binary64
 *      environment with rounding to nearest, gradual underflow and explicit contraction only.
 * @note A missing derivative bound permits position screening. Stationarity may remain unknown.
 */
[[nodiscard]] std::expected<BoundedResult, BoundedFailure>
bounded(const BoundedPlan& plan, screen::RefinementOptions options);
} // namespace conjkit::index
