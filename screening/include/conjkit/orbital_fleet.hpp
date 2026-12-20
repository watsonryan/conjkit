/**
 * @file orbital_fleet.hpp
 * @brief Screen bounded trajectories against changing volumes on a common TAI grid.
 * @author Watson
 */
#pragma once

#include <conjkit/index.hpp>
#include <conjkit/trajectory.hpp>

/// @brief Geometric coverage of every requested pair and time interval.
namespace conjkit::orbital_fleet {

/// @brief Choice of traversal for the same geometric query.
enum class Mode {
    exhaustive, ///< Refine all pairs without taking a broad-phase shortcut.
    indexed     ///< Check each complete relative Bernstein hull before any refinement.
};

/// @brief An immutable catalog with a volume profile aligned to its exact TAI edges.
struct Plan {
    const trajectory::Ledger& ledger; ///< Owning products, controls, bounds and provenance.
    std::span<const std::optional<schedule::Sweep>> volumes; ///< One sweep or gap per slab.
    digest::Hash volume_profile;       ///< Nonzero identity of the shape and uncertainty model.
    screen::RefinementOptions options; ///< Tolerance and work limits per pair-slab.
    std::optional<std::uint64_t> protected_id{}; ///< Protected role, or all unordered pairs.
};

/// @brief Source support and contact coverage of one closed pair-time interval.
struct Record {
    std::size_t primary_segment;         ///< Original primary segment, if available.
    std::size_t secondary_segment;       ///< Original secondary segment, if available.
    trajectory::Status primary_status;   ///< Primary interpolation support.
    trajectory::Status secondary_status; ///< Secondary interpolation support.
    bool primary_bounded;   ///< A physical position bound was available for the primary.
    bool secondary_bounded; ///< A physical position bound was available for the secondary.
    fleet::Status status;   ///< Any-time geometric disposition including gaps and unresolved work.
};

/// @brief One ordered pair with every original grid boundary, visit and unresolved cell.
struct Pair {
    std::uint64_t primary;         ///< Protected object or first object in input order.
    std::uint64_t secondary;       ///< Other object in the comparison.
    digest::Hash primary_source;   ///< Primary source, revision and bound provenance.
    digest::Hash secondary_source; ///< Secondary source, revision and bound provenance.
    std::vector<Record> records;   ///< One per required pair-slab, in time order.
    schedule::Study detail; ///< Coalesced visits, stationary regions, one-sided limits and proofs.
};

/// @brief Reason the analysis could not prove a unique nominal closest approach.
enum class MinimumIssue {
    stale,            ///< Pair, source provenance or requested index does not match the ledger.
    missing_coverage, ///< At least one interval lacks usable support.
    work_limit,       ///< A depth or node limit interrupted refinement.
    no_visit,         ///< All candidate contacts were excluded.
    unconfirmed, ///< Tangency or another candidate lacks a certified interior or boundary contact.
    multiple_visits,   ///< The whole pair has more than one retained visit.
    plateau,           ///< Range is constant over a nonzero interval.
    competing_extrema, ///< The range trends do not isolate one decreasing-to-increasing transition.
    unsupported_boundary, ///< A one-sided limit or physical join lacks evidence for uniqueness.
    unproved_curvature,   ///< Strict convexity over a stationary band was not established.
    time_range            ///< The time scale does not admit outward rounding of this interval.
};

/// @brief Locate a unique nominal minimum or identify what prevented the proof.
/// @param pair Closed pair timeline from scan.
/// @param ledger Original normalized input.
/// @param visit Optional visit index for a local result.
/// @return A certified TCA bracket or the reason the minimum remains unresolved.
[[nodiscard]] std::expected<TcaWindow, MinimumIssue>
diagnose_minimum(const Pair& pair, const trajectory::Ledger& ledger,
                 std::optional<std::size_t> visit = {});

/// @brief Prove a unique nominal minimum using the complete timeline or one confirmed visit.
/// @param pair Ordered pair returned by scan for the supplied ledger.
/// @param ledger Immutable normalized source brackets.
/// @param visit Select one visit, or omit to require a single global minimum.
/// @return Outward-rounded bracket or no result when competing minima cannot be excluded.
[[nodiscard]] std::optional<TcaWindow> minimum(const Pair& pair, const trajectory::Ledger& ledger,
                                               std::optional<std::size_t> visit = {});

/// @brief An owning geometric audit independent of the lifetime of the input plan.
struct Study {
    digest::Hash snapshot{}; ///< Catalog, actual controls, method version, work and shape identity.
    digest::Hash ledger{};   ///< Frozen source, normalization and grid identity.
    digest::Hash volume_profile{}; ///< Screening profile supplied with the plan.
    ReferenceFrame frame{};        ///< Common inertial axes of the analysis.
    index::Coverage coverage{};    ///< Counts of pair-slabs, independent of the visit count.
    std::vector<Pair> pairs;       ///< Full timelines in input order, including separated pairs.

    /// @brief Check every slab for a definite contact decision and every visit for confirmation.
    /// @return False for missing geometry, faults, unconfirmed candidates or unaccounted work.
    /// @note This does not require exact entry times, range extrema or a resolved TCA.
    [[nodiscard]] bool classified() const noexcept;
};

/// @brief Structural, arithmetic-environment or refinement-policy errors.
using Failure = index::BoundedFailure;

/**
 * @brief Traverse all required ordered pairs over the complete normalized request.
 * @param plan Borrowed trajectories and volume profile valid for the duration of this call.
 * @param mode Indexed rejection by positive margin, or exhaustive refinement.
 * @return Complete geometric audit or a structural error. Inspect unresolved and missing work.
 * @pre Stable strict IEEE binary64 environment with round-to-nearest and gradual underflow.
 * @note This is an any-time test. Use Pair::detail and schedule::Study::retain_at_tca()
 *       separately for screening at candidate range minima.
 */
[[nodiscard]] std::expected<Study, Failure> scan(const Plan& plan, Mode mode = Mode::indexed);
} // namespace conjkit::orbital_fleet
