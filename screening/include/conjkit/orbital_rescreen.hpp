/**
 * @file orbital_rescreen.hpp
 * @brief Compare visits along supplied nominal, candidate, dispersion and reconstructed paths.
 * @author Watson
 */
#pragma once

#include <conjkit/manifest.hpp>
#include <conjkit/orbital_shards.hpp>

#include <string_view>

namespace conjkit::rescreen {
/// @brief Scenario relationship to independently supplied trajectories.
enum class Role {
    candidate,     ///< One proposed replacement trajectory.
    dispersion,    ///< Perturbed realization of a named candidate.
    reconstruction ///< Reconstructed actual trajectory linked to its candidate.
};

/// @brief One expected source revision, listed independently from supplied replacements.
struct RequiredTrajectory {
    std::uint64_t id; ///< Nonzero scenario key unique in this study.
    Role role;        ///< Scenario kind.
    std::optional<std::uint64_t>
        parent_id;       ///< Direct candidate for a dispersion or reconstruction.
    digest::Hash ledger; ///< Required identity of the complete replacement ledger.
};

/// @brief Catalog and scenario obligations at the campaign cutoff.
struct Requirements {
    digest::Hash nominal; ///< Expected nominal ledger identity.
    std::span<const std::uint64_t>
        secondaries; ///< All required object IDs except the protected one.
    std::span<const RequiredTrajectory> scenarios; ///< Every required propagated alternative.
};

/// @brief Complete replacement trajectory on the nominal grid.
struct Replacement {
    std::uint64_t id;                 ///< Expected scenario key.
    const trajectory::Ledger& ledger; ///< Same grid, frame and secondary products as nominal.
};

/// @brief Contact comparison between two geometric screens.
enum class VisitChange {
    introduced, ///< New confirmed visit in an interval with verified prior separation.
    removed,    ///< Prior confirmed visit with verified replacement separation.
    repeated,   ///< One-to-one compatible visits with identical retained time brackets.
    shifted,    ///< One-to-one compatible visits with changed, overlapping brackets.
    ambiguous,  ///< Incompatible segments, uncertain contact or nonunique association.
    uncovered   ///< Missing or invalid coverage precludes comparison.
};

/// @brief Exact reference to a visit or one continuous piece of it across source boundaries.
struct VisitRef {
    digest::Hash snapshot;  ///< Geometric study containing this visit.
    std::size_t pair;       ///< Index of the ordered pair in that study.
    std::size_t visit;      ///< Original schedule visit, before splitting at impulses.
    std::size_t first_cell; ///< First retained cell for this piece.
    std::size_t end_cell;   ///< Exclusive upper cell index.
    bool confirmed;         ///< This piece contains at least one confirmed point.
};

/// @brief Shape of the overlap graph, independent of confirmation and one-to-one identity.
enum class VisitTopology {
    simple,      ///< A single overlap or no candidate association.
    split,       ///< One nominal piece intersects multiple replacement pieces.
    merged,      ///< Multiple nominal pieces intersect one replacement piece.
    many_to_many ///< Both sides have competing partners.
};

/// @brief One visit association or a piece with ambiguous or missing coverage.
struct VisitDelta {
    std::uint64_t primary;               ///< Protected object.
    std::uint64_t secondary;             ///< Matched catalog object.
    VisitChange change;                  ///< Outcome for this association.
    std::optional<VisitRef> nominal;     ///< Earlier piece, from nominal or parent as applicable.
    std::optional<VisitRef> replacement; ///< Alternative piece.
    VisitTopology topology{}; ///< Split or merge evidence remains unresolved for identity.
};

/// @brief A distribution or model break that prevents a whole-scenario conclusion.
struct Interruption {
    std::uint64_t scenario{};            ///< Zero for the baseline.
    trajectory::Transition transition{}; ///< Affected source and exact TAI epoch.
};

/// @brief Entire analysis of one required replacement.
struct BoundedScenario {
    std::uint64_t id;                       ///< Stable scenario key.
    Role role;                              ///< Candidate, dispersion or reconstruction.
    std::optional<std::uint64_t> parent_id; ///< Related candidate if applicable.
    orbital_fleet::Study study; ///< All pair-slabs and visits regardless of comparison outcome.
    std::vector<VisitDelta> changes;           ///< Relative to the original nominal ledger.
    std::vector<VisitDelta> against_candidate; ///< Additional comparison with the named candidate.
};

/// @brief Full nominal campaign and all scenarios sorted by ID.
struct Campaign {
    digest::Hash identity{};      ///< Canonical manifest, requirements, source and method identity.
    digest::Hash manifest{};      ///< SHA-256 of the canonical encoded run at the original cutoff.
    orbital_fleet::Study nominal; ///< All original pair timelines.
    std::vector<BoundedScenario> scenarios; ///< Ordered alternative studies and visit deltas.

    std::vector<Interruption>
        interruptions{}; ///< Invalid histories retained alongside the geometry.

    /// @return True for classified visits, localized contact cells and unique associations.
    /// @note Check currency and readiness separately. A complete campaign can include new hits.
    [[nodiscard]] bool complete() const noexcept;
};

/// @brief Invalid duty, stale source or unverified worker output.
enum class BoundedError {
    primary_required,  ///< A nominal protected role is required.
    invalid_inventory, ///< Object or scenario obligations are inconsistent or incomplete.
    invalid_parent,    ///< Candidate ancestry is absent or invalid.
    stale,         ///< The supplied ledger or prior manifest differs from the expected identity.
    misaligned,    ///< Incompatible source grid, frame, protected object or comparison product.
    worker_failure ///< Frozen dispatch or coordinator verification failed.
};

/// @brief Name a bounded rescreening failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(BoundedError error) noexcept {
    switch (error) {
    case BoundedError::primary_required:
        return "primary_required";
    case BoundedError::invalid_inventory:
        return "invalid_inventory";
    case BoundedError::invalid_parent:
        return "invalid_parent";
    case BoundedError::stale:
        return "stale";
    case BoundedError::misaligned:
        return "misaligned";
    case BoundedError::worker_failure:
        return "worker_failure";
    }
    return "unknown";
}

/// @brief Errors that stop execution. A completed campaign may still have unresolved geometry.
using BoundedFailure =
    std::variant<BoundedError, fleet::Error, schedule::Error, manifest::Error, shards::Error>;

/// @brief Compare all independently propagated alternatives with the original full screen.
/// @param plan Normalized nominal fleet with one protected ID.
/// @param required Expected nominal identity, comparison objects and requested scenarios.
/// @param variants One ledger per requirement in arbitrary order.
/// @param run Original complete input manifest.
/// @param pairs_per_shard Positive to execute and exhaustively verify bounded jobs locally.
///        Zero selects a direct indexed screen.
/// @return Full campaign including unresolved geometry or a structural failure.
[[nodiscard]] std::expected<Campaign, BoundedFailure> bounded(const orbital_fleet::Plan& plan,
                                                              const Requirements& required,
                                                              std::span<const Replacement> variants,
                                                              const manifest::Run& run,
                                                              std::size_t pairs_per_shard = 0);

/// @brief Recheck manifest currency on every required pair over the full request interval.
/// @param campaign Prior orbital campaign.
/// @param previous Original manifest at its cutoff.
/// @param latest Current complete artifact inventory.
/// @param now TAI review time.
/// @return First detected change, current, or a malformed or mismatched input error.
[[nodiscard]] std::expected<manifest::Change, BoundedFailure> current(const Campaign& campaign,
                                                                      const manifest::Run& previous,
                                                                      const manifest::Run& latest,
                                                                      Instant now);
} // namespace conjkit::rescreen
