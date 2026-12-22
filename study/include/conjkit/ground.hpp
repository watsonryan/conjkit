/**
 * @file ground.hpp
 * @brief Replay one CDM and check each required alternative against the protected catalog.
 * @author Watson
 */
#pragma once
#include <conjkit/io/products.hpp>
#include <conjkit/io/transport.hpp>
#include <conjkit/analysis.hpp>
#include <conjkit/assessment.hpp>
#include <conjkit/audit.hpp>
#include <conjkit/history.hpp>
#include <conjkit/manifest.hpp>
#include <conjkit/multistep.hpp>
#include <conjkit/orbital_rescreen.hpp>
#include <memory>
#include <string_view>
#include <utility>
#include <variant>

/// @brief Offline review of one CDM encounter within a larger bounded catalog.
namespace conjkit::ground {
/// @brief Stable event ID for one ordered pair, including pairs without an alert.
struct Duty {
    std::uint64_t secondary; ///< Ledger object ID.
    std::uint64_t event;     ///< Distinct nonzero event ID, also required for non-alerts.
};
/// @brief One archived provider receipt. Duplicate deliveries have distinct archive IDs.
struct Delivery {
    std::uint64_t archive;                ///< Local receipt ID.
    std::uint64_t provider;               ///< Message namespace.
    std::string_view kvn;                 ///< Original CDM bytes.
    analysis::Delivery receipt;           ///< Delivery evidence including actual receipt time.
    ReportingProfile profile;             ///< Applicable reporting profile.
    std::optional<Instant> valid_until{}; ///< Exclusive provider expiration when known.
};
/// @brief Inclusive residual limits for independent estimates at the same TAI knot and frame.
struct IndependentAssociation {
    double position_limit_m;   ///< Maximum Euclidean position residual in meters.
    double velocity_limit_m_s; ///< Maximum Euclidean velocity residual in meters per second.
};
/// @brief Numerical settings for short-encounter selection and post-maneuver support.
struct Policy {
    std::variant<encounter::Independent, hall::Matrix6>
        dependence;                      ///< Explicit SI cross block or independence.
    assessment::Policy planning;         ///< Inclusive escalation threshold.
    double post_limit;                   ///< Inclusive upper limit on each required alternative.
    Instant review_by;                   ///< First overdue instant.
    std::size_t max_samples{8193};       ///< Time integration work limit.
    std::uint64_t association_ns{10000}; ///< Maximum provider versus local TCA discrepancy.
    sequence::Mode reduction{sequence::Mode::automatic}; ///< First count stage.
    sequence::Mode integral{sequence::Mode::automatic};  ///< Second count stage.
    digest::Hash enclosure_provenance{}; ///< Authorized independent overlap calculation.
    /// @brief Require exact shared states unless independent estimates are explicitly declared.
    std::optional<IndependentAssociation> association{};
    multistep::VelocityCheck velocity_check{
        multistep::VelocityCheck::diagonal_and_cross}; ///< PcMultiStep velocity quality gate.
    pc::CovariancePolicy covariance_policy{
        pc::CovariancePolicy::cara}; ///< Local covariance handling.
};
/// @brief Hash the combined hard-body radius and the screening volume profile together.
/// @param radius_m Positive combined hard-body radius in meters.
/// @param volume_profile Bound screening profile identity.
/// @return Canonical manifest radius identity, or zero for invalid arguments.
[[nodiscard]] digest::Hash radius_digest(double radius_m, const digest::Hash& volume_profile);
/// @brief Hash the complete UTC schedule including its exclusive end.
/// @param table Pinned Earth time offsets.
/// @return Canonical identity for the frames and time inventory input.
[[nodiscard]] digest::Hash offset_digest(io::OffsetTable table);
/// @brief Bind the actual volume sweeps, controls and geometry to the screening inventory.
/// @param plan Nominal screening request.
/// @return Stable input identity or an empty digest for an invalid plan.
[[nodiscard]] digest::Hash screening_digest(const orbital_fleet::Plan& plan);
/// @brief Frozen inputs borrowed for one synchronous invocation.
struct Request {
    const manifest::Run& run;     ///< Original versioned inventory and information cutoff.
    orbital_fleet::Plan nominal;  ///< Protected ledger, volumes, tolerance and work limits.
    std::span<const Duty> duties; ///< Independently specified full population of secondaries.
    std::uint64_t nominal_id;     ///< Reserved scenario ID for the nominal screen.
    std::span<const rescreen::RequiredTrajectory> required; ///< Obligations independent of results.
    std::span<const rescreen::Replacement>
        replacements;                   ///< Complete independently propagated alternatives.
    std::span<const Delivery> messages; ///< Original deliveries, including corrections.
    std::uint64_t selected;             ///< Archive ID of the active CDM study.
    io::OffsetTable table;              ///< Pinned UTC history.
    Policy policy;                      ///< Local numerical and review settings.
    std::size_t pairs_per_job;          ///< Positive worker partition width.
};
/// @brief Independent observations, bounds, review state and timing rules.
struct Review {
    const manifest::Run& latest;          ///< Newest full inventory at review time.
    Instant now;                          ///< TAI review time.
    audit::Cutoff truth;                  ///< Independent population hash and information cutoff.
    std::span<const audit::Label> labels; ///< Independently derived event labels.
    audit::Rules rules;                   ///< Explicit one-to-one mapping and timing limits.
    std::span<const evidence::Record> bounds; ///< Separately established overlap enclosures.
    std::span<const audit::Attempt> actions;  ///< Recorded acknowledgments with actual triggers.
    bool coordinated{};                       ///< Required external coordination completed.
    bool acknowledged{};                      ///< Required participants have acknowledged.
    bool analyst_reviewed{};                  ///< Analyst review recorded.
    bool independent_check{};                 ///< Independent reconstruction checked.
    const shards::BoundedReport*
        workers{}; ///< Optional additional nominal distributed replay to reconcile.
    std::optional<Instant> calculated{}; ///< Local completion time, defaulting to assessment time.
};
/// @brief Execution failure independent of scientific uncertainty or incomplete review.
enum class Error {
    revision,    ///< Inadmissible revision. The cause of the failure names the product.
    lineage,     ///< Missing or inconsistent execution, parent or trial evidence.
    clock,       ///< Calculation falls outside the cutoff-to-assessment interval.
    inventory,   ///< Invalid duties, manifest, source revision or limits.
    message,     ///< Missing or inconsistent active CDM or time metadata.
    screening,   ///< Invalid, missing, stale or misaligned trajectory or worker data.
    probability, ///< The local study could not execute.
    history,     ///< Invalid provider archive.
    evidence,    ///< Malformed or duplicate evidence.
    audit        ///< Inconsistent audit request.
};

/// @brief Name a ground failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::revision:
        return "revision";
    case Error::lineage:
        return "lineage";
    case Error::clock:
        return "clock";
    case Error::inventory:
        return "inventory";
    case Error::message:
        return "message";
    case Error::screening:
        return "screening";
    case Error::probability:
        return "probability";
    case Error::history:
        return "history";
    case Error::evidence:
        return "evidence";
    case Error::audit:
        return "audit";
    }
    return "unknown";
}

/// @brief What the component of a stage reported, or nothing when the stage refused on its
/// own check.
using Cause =
    std::variant<std::monostate, manifest::Issue, io::ParseError, rescreen::BoundedFailure,
                 history::Error, multistep::Error, assessment::Error, audit::Error>;

/// @brief A refused calculation: the stage that stopped and the component failure behind it.
/// @details The error of prepare(), scope() and replay(). It converts from an Error for a
/// stage that refuses on its own check, and compares equal to an Error exactly when that
/// error is its reason.
struct Failure {
    Error reason{}; ///< Stage that stopped.
    Cause cause{};  ///< Failure of the component that the stage called, if one failed.

    /// @brief Describe a stage that stopped.
    /// @param stage Stage that stopped.
    /// @param component Failure of the component that the stage called, if one failed.
    Failure(Error stage, Cause component = {}) : reason(stage), cause(std::move(component)) {}

    /// @brief Compare the stage of a failure with an error.
    /// @param failure Refused calculation.
    /// @param error Error to compare with the stage.
    /// @return True if that stage stopped.
    [[nodiscard]] friend bool operator==(const Failure& failure, Error error) noexcept {
        return failure.reason == error;
    }
};

/// @brief Name the component failure behind a refused calculation.
/// @param failure Error of prepare(), scope() or replay().
/// @return Stable identifier of the component error, the message of a rejected CDM, or an
/// empty string when the stage refused on its own check. Valid while the failure lives.
[[nodiscard]] std::string_view cause_name(const Failure& failure) noexcept;

/// @brief Snapshot bindings and logical byte counts for one successful preparation.
struct PreparationStats {
    std::size_t binds{};          ///< Complete snapshot bindings.
    std::size_t manifest_bytes{}; ///< Canonical inventory bytes hashed, including the checksum.
    std::size_t receipt_bytes{};  ///< CDM bytes incorporated in the archive digest through cutoff.
    /// @brief Compare binding and byte counts across lookups.
    friend bool operator==(const PreparationStats&, const PreparationStats&) = default;
};
/// @brief Owning, read-only evidence lookup. It retains no caller storage.
class Prepared {
  public:
    /// @brief Private implementation of the immutable event and scenario indexes.
    struct Index;
    /// @return Binding and logical byte counts, excluding any later independent replay.
    [[nodiscard]] PreparationStats stats() const noexcept;
    /// @brief Retrieve one normalized evidence request without reading the original inventory.
    /// @param event Required event ID.
    /// @param scenario Nominal or replacement ID.
    /// @return Independent evidence domain or a typed error for an unknown key.
    [[nodiscard]] std::expected<evidence::Scope, Error> scope(std::uint64_t event,
                                                              std::uint64_t scenario) const;

  private:
    /// @brief Only verified, complete source metadata can initialize a lookup.
    /// @param index Owned snapshot metadata.
    explicit Prepared(std::shared_ptr<const Index> index) : index_(std::move(index)) {}
    std::shared_ptr<const Index> index_; ///< Shared immutable metadata without source spans.
    friend std::expected<Prepared, Failure> prepare(const Request& request);
};
/// @brief Bind a single immutable snapshot for all evidence requests.
/// @param request Selected receipts, full inventory, models and candidate obligations.
/// @return Reusable, indexed domains, or the stage that refused with its cause.
[[nodiscard]] std::expected<Prepared, Failure> prepare(const Request& request);

/// @brief The independent post-encounter review for one required secondary.
struct Secondary {
    Duty duty;                ///< Stable ordered comparison.
    audit::Findings findings; ///< All alternatives, including adverse contacts and missing support.
};
/// @brief Completed replay. Check ready_for_review() for outstanding findings.
struct Result {
    rescreen::Campaign campaign;   ///< Full bounded nominal and alternative pair ledgers.
    manifest::Change currency;     ///< Current dependency and expiration status.
    multistep::Result calculation; ///< All executed stages, usage and selector trace.
    evidence::Record local;   ///< Local probability or count without inferred negative evidence.
    history::History history; ///< Delivered observations and their association and lifetime.
    assessment::Assessment assessment;     ///< Nominal disposition at the information cutoff.
    audit::Observation observation;        ///< Event bracket and associated provider notification.
    audit::Report audit;                   ///< Strict comparison with independent truth.
    std::vector<Secondary> secondaries;    ///< One complete review per required secondary.
    std::vector<evidence::Record> support; ///< Submitted independent records for replay.
    std::size_t unassessed; ///< Required pair/scenario studies lacking classification or evidence.
    bool reconciled;        ///< Any additional worker replay matched the frozen nominal study.
    /// @return True only for a complete, current study ready for further human review.
    [[nodiscard]] bool ready_for_review() const noexcept;
};
/// @brief Identify the independent overlap study for the full replay interval.
/// @param request Frozen study inputs.
/// @param event Event ID for the requested pair.
/// @param scenario Nominal or required alternative.
/// @return Context for independent evidence, or the stage that refused with its cause. No
/// numerical claim is made.
[[nodiscard]] std::expected<evidence::Scope, Failure>
scope(const Request& request, std::uint64_t event, std::uint64_t scenario);
/// @brief Execute a bounded catalog replay with one selected short encounter.
/// @param request Frozen manifest, duties, policy, messages and normalized trajectory inputs.
/// @param review Independent controls and recorded actions.
/// @return Full evidence, or the stage that stopped with its cause. No result authorizes a
/// command.
[[nodiscard]] std::expected<Result, Failure> replay(const Request& request, const Review& review);
} // namespace conjkit::ground
