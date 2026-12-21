/**
 * @file audit.hpp
 * @brief Compare complete labeled histories and check evidence before independent review.
 * @author Watson
 */
#pragma once
#include <conjkit/assessment.hpp>
#include <conjkit/digest.hpp>
#include <conjkit/evidence.hpp>
#include <span>
#include <string_view>
#include <vector>

/// @brief Ground replay metrics and evidence requirements, with no command or clearance output.
namespace conjkit::audit {
/// @brief Common information boundary, independent of the method used to analyze it.
struct Cutoff {
    Instant at;              ///< Last available receipt in TAI.
    digest::Hash population; ///< Shared input population, protected set, domain and exclusions.
};
/// @brief Independent, unordered input list of role-sensitive encounter identities.
struct Event {
    std::uint64_t id;        ///< Nonzero ID unique within this side of the comparison.
    std::uint64_t primary;   ///< Protected object.
    std::uint64_t secondary; ///< Other object.
    TcaWindow time;          ///< Closed bracket around one minimum.
};
/// @brief The exact received notification against which a response is credited.
struct Trigger {
    std::uint64_t id;      ///< Nonzero notification identity.
    std::uint64_t version; ///< Nonzero revision within the notification history.
    Instant received;      ///< Earliest instant when a response can address this revision.
    std::optional<Instant> created{};        ///< Original creation epoch, distinct from receipt.
    std::uint64_t provider{};                ///< Provider namespace for message identity.
    std::optional<Instant> inactive_since{}; ///< First supersession, expiration or cancellation.
    bool canceled{};                         ///< This revision is itself a cancellation.
    /// @brief Require the same notification, revision and receipt.
    /// @param other Independently recorded trigger.
    /// @return True if all fields match.
    bool operator==(const Trigger& other) const noexcept = default;
};
/// @brief One independently labeled retained event.
struct Label {
    Event event;                      ///< Expected identity.
    bool emergency;                   ///< Provider emergency delivered by the cutoff.
    bool plan;                        ///< Local planning escalation required.
    std::optional<Instant> deadline;  ///< Required action must precede this TAI instant.
    std::optional<Trigger> trigger{}; ///< Independent cause required for response credit.
};
/// @brief Additional acknowledgment, retained even if a later attempt succeeds.
struct Attempt {
    Instant at;                     ///< Recorded action time.
    std::optional<Trigger> trigger; ///< Absent for a local action without acknowledgment.
};
/// @brief What a pipeline actually produced at the same cutoff.
struct Observation {
    Event event;                   ///< Observed encounter identity.
    assessment::Priority priority; ///< Actual local assessment.
    bool retained_emergency;       ///< Recorded evidence survived replay.
    bool unresolved;               ///< Coverage or model failure remains.
    bool cleared;                  ///< A negative release was recorded by the system being audited.
    std::optional<Instant> acted;  ///< Actual response time, if any.
    std::optional<Trigger> trigger{}; ///< Receipt bound to the observed action.
    std::vector<Attempt> retries{};   ///< Additional responses at this event.
};
/// @brief One possible association. Several per side indicate ambiguity.
struct Link {
    std::uint64_t reference; ///< Independent label ID.
    std::uint64_t candidate; ///< Pipeline output ID.
};
/// @brief Independently established tolerances and local-to-reference mapping.
struct Rules {
    std::uint64_t gap_ns{};              ///< Maximum separation for discovering associations.
    std::uint64_t width_ns{};            ///< Largest verified observation bracket.
    std::uint64_t endpoint_ns{};         ///< Maximum corresponding endpoint error.
    std::span<const Link> mapping{};     ///< Explicit one-to-one equivalences in this snapshot.
    std::uint64_t bin_ns{1'000'000'000}; ///< Width of workload intervals.
    std::size_t unassessed{};            ///< Missing or unresolved ranges, including non-alerts.
};
/// @brief One retained attempt at a required response.
struct Response {
    std::uint64_t reference; ///< Independent event key.
    Instant at;              ///< Time of action.
    bool linked;             ///< Correct active trigger and receipt.
    bool timely;             ///< Also precedes the exclusive deadline.
};
/// @brief Observed effort binned by earliest event time and response time.
struct Work {
    std::uint64_t bin;     ///< Interval ordinal from INT64_MIN nanoseconds of TAI.
    std::size_t events{};  ///< All observed events including monitors.
    std::size_t plans{};   ///< Events assigned to planning.
    std::size_t actions{}; ///< Responses, including invalid attempts.
};
/// @brief Counts and exact association graph for a full replay.
struct Report {
    std::vector<Link> links; ///< All possible associations, sorted by reference then candidate.
    std::vector<std::uint64_t> missing_ids; ///< Unrepresented labels in ascending ID order.
    std::vector<std::uint64_t> extra_ids;   ///< Unmatched observations in ascending ID order.
    std::size_t expected{};                 ///< Labeled encounters.
    std::size_t matched{};                  ///< Unique one-to-one associations only.
    std::size_t missed{};                   ///< Labels without any possible association.
    std::size_t extra{};                    ///< Candidates absent from the labels.
    std::size_t splits{};                   ///< Labels with multiple candidate matches.
    std::size_t merged{};                   ///< Candidates with multiple possible labels.
    std::size_t unresolved{};               ///< Output events retaining uncertainty.
    std::size_t false_clearances{};         ///< Released retained events or unresolved candidates.
    std::size_t lost_emergency{}; ///< Delivered emergency without an unambiguous retained receipt.
    std::size_t missed_escalations{}; ///< Required planning response absent or ambiguous.
    std::size_t late{};           ///< Missing or unconfirmed timely responses at closed deadlines.
    std::size_t uncertain_time{}; ///< Unique candidates lacking endpoint agreement.
    std::size_t unverified_responses{};    ///< Missing, unbound or premature required actions.
    std::size_t unnecessary_escalations{}; ///< Planning actions without a matching requirement.
    bool strict{};            ///< True for verified timing, lineage and population accounting.
    std::size_t observed{};   ///< Number of observations including extras.
    std::size_t unassessed{}; ///< Requested intervals missing from the comparison.
    std::size_t unmapped{};   ///< Unique matches lacking independently mapped IDs.
    std::size_t pending{};    ///< Missing response before an open deadline.
    std::size_t invalid_attempts{};      ///< Unlinked, premature, inactive or late attempts.
    std::uint64_t worst_endpoint_ns{};   ///< Largest endpoint error of any unique association.
    std::vector<Response> responses;     ///< Every attempt against a matched obligation.
    std::vector<Work> workload;          ///< Nonempty workload bins in time order.
    std::vector<std::uint64_t> wide_ids; ///< Candidate windows exceeding the width limit.
    std::vector<std::uint64_t> extra_plan_ids;     ///< Escalations without matching duty.
    std::vector<std::uint64_t> lost_emergency_ids; ///< Reference alerts that were not preserved.
    std::vector<std::uint64_t> missed_plan_ids;    ///< Required planning actions without support.
    /// @brief Fraction of observations with a verified counterpart.
    /// @return Undefined for an empty observation list.
    [[nodiscard]] std::optional<double> precision() const noexcept;
    /// @brief Fraction of labels with one unambiguous counterpart.
    /// @return No fraction for an empty label population.
    [[nodiscard]] std::optional<double> recall() const noexcept;
    /// @brief Check preservation, response and coverage. Extra plans prevent completion.
    /// @return True for a nonempty labeled set with no unexplained loss, ambiguity or adverse
    /// action.
    [[nodiscard]] bool complete() const noexcept;
};
/// @brief Structural failures preventing a comparison.
enum class Error {
    different_cutoff, ///< Reference and pipeline had different inputs or knowledge times.
    identity,         ///< Invalid, duplicate or unrequested identity.
    invalid,          ///< Invalid field or observation from the future.
    invalid_limit     ///< Risk limit must be positive, finite and no greater than one.
};

/// @brief Name an audit failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::different_cutoff:
        return "different_cutoff";
    case Error::identity:
        return "identity";
    case Error::invalid:
        return "invalid";
    case Error::invalid_limit:
        return "invalid_limit";
    }
    return "unknown";
}
/// @brief Match all possible time-compatible pairs before evaluating labels.
/// @param reference Independent knowledge boundary.
/// @param labels Every retained event from the reference.
/// @param candidate Pipeline knowledge boundary.
/// @param observations All pipeline records, without probability filtering.
/// @param tolerance_ns Allowable separation between closed time intervals in nanoseconds.
/// @param endpoint_ns Maximum error of each corresponding bracket endpoint, defaulting to
/// tolerance_ns.
/// @return Complete graph and conservative counts or a structural error.
[[nodiscard]] std::expected<Report, Error> compare(Cutoff reference, std::span<const Label> labels,
                                                   Cutoff candidate,
                                                   std::span<const Observation> observations,
                                                   std::uint64_t tolerance_ns,
                                                   std::optional<std::uint64_t> endpoint_ns = {});

/// @brief Verify coverage, timing, identity and causality for the same frozen population.
/// @param reference Authoritative cutoff and population.
/// @param labels Independently established labels.
/// @param candidate Candidate cutoff and population.
/// @param observations Candidate outputs and explicit response attempts.
/// @param rules Mandatory limits and identity mapping.
/// @return Strict report or a structural error.
[[nodiscard]] std::expected<Report, Error> verify(Cutoff reference, std::span<const Label> labels,
                                                  Cutoff candidate,
                                                  std::span<const Observation> observations,
                                                  Rules rules);
/// @brief Review context and independent workflow evidence.
struct Review {
    digest::Hash run;       ///< Current run manifest digest, including the required scenarios.
    Instant now;            ///< Review epoch.
    double limit;           ///< Inclusive upper post-maneuver probability threshold.
    bool coordinated;       ///< External coordination complete.
    bool acknowledged;      ///< Independent acknowledgment received.
    bool analyst_reviewed;  ///< Analyst disposition recorded.
    bool independent_check; ///< Independent verification performed.
    std::span<const evidence::Scope> scopes{}; ///< Independently pinned request per scenario.
};
/// @brief One nominal alternative or dispersion case, aggregated over all required assets.
struct Variant {
    std::uint64_t id;          ///< Nonzero scenario identity.
    digest::Hash run;          ///< Manifest against which the evidence was computed.
    Instant valid_until;       ///< Exclusive expiration.
    bool complete;             ///< Every required pair, segment, and model resolved.
    bool robust_geometry;      ///< Geometry meets the study margins.
    bool no_adverse_secondary; ///< Secondary screening meets the study policy.
    bool reconstructed;        ///< Required trajectory updates and reconstruction reconciled.
    std::optional<double> post_pc_upper; ///< Legacy diagnostic only. Cannot establish readiness.
    std::optional<evidence::Record> support{}; ///< Scoped post-maneuver evidence.
};
/// @brief Independent counts of reasons that the study requires more work.
struct Findings {
    bool workflow_pending{};    ///< A coordination, review or acknowledgment condition is unmet.
    std::size_t missing{};      ///< Absent variants.
    std::size_t stale{};        ///< Expired results.
    std::size_t invalidated{};  ///< Evidence from a different run.
    std::size_t unresolved{};   ///< Missing coverage or probability support.
    std::size_t geometry{};     ///< Geometry not established.
    std::size_t new_risk{};     ///< Adverse secondary risk not excluded.
    std::size_t unreconciled{}; ///< Trajectory update pending.
    std::size_t excess_risk{};  ///< Probability limit exceeded.
    std::size_t assessed{};     ///< Submitted variants.
    /// @brief Check completeness for review without authorizing execution.
    /// @return True if every workflow and scenario check passed.
    [[nodiscard]] bool ready_for_review() const noexcept;
};
/// @brief Compare the required variant inventory to submitted evidence.
/// @param policy Current run, clock, limit and independent workflow state.
/// @param required Complete authoritative list, including dispersions.
/// @param cases Per-variant evidence over all affected assets.
/// @return Counts of unmet conditions or an invalid request error.
[[nodiscard]] std::expected<Findings, Error>
review(Review policy, std::span<const std::uint64_t> required, std::span<const Variant> cases);
} // namespace conjkit::audit
