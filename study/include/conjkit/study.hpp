/**
 * @file study.hpp
 * @brief Freeze independent supplied trajectories and compare every required encounter and method.
 * @author Watson
 */
#pragma once

#include <conjkit/adapters.hpp>
#include <conjkit/catalog.hpp>
#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/evidence.hpp>
#include <conjkit/io/trajectory.hpp>
#include <conjkit/methods.hpp>
#include <conjkit/orbital_fleet.hpp>
#include <conjkit/units.hpp>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>

/// @brief Ground research on prepared products. No command or propagation authority.
namespace conjkit::study {
/// @brief Case preparation and transaction faults.
enum class Error {
    invalid_input,         ///< Invalid shape, frame, time, limits or work request.
    invalid_inventory,     ///< Duplicate, unknown, unbound or missing input.
    unavailable_revision,  ///< Required product not available at the frozen cutoff.
    invalid_lineage,       ///< Unknown or cyclic parent, duplicate change or missing provenance.
    duplicate_uncertainty, ///< An error component has two statistical owners.
    reference_only = 6,    ///< An external reference has no executable adapter.
    wrong_input,           ///< Method incompatible with the declared source.
    invalid_options,       ///< Unsupported settings or exhausted preparation budget.
    sink_failure,          ///< A destination rejected a result.
    inconsistent_inventory ///< Required output keys differ from the frozen duties.
};
/// @brief Describe a rejected study without losing the typed cause.
/// @param error Preparation or execution error.
/// @return Stable identifier for a host diagnostic.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_input:
        return "invalid_input";
    case Error::invalid_inventory:
        return "invalid_inventory";
    case Error::unavailable_revision:
        return "unavailable_revision";
    case Error::invalid_lineage:
        return "invalid_lineage";
    case Error::duplicate_uncertainty:
        return "duplicate_uncertainty";
    case Error::reference_only:
        return "reference_only";
    case Error::wrong_input:
        return "wrong_input";
    case Error::invalid_options:
        return "invalid_options";
    case Error::sink_failure:
        return "sink_failure";
    case Error::inconsistent_inventory:
        return "inconsistent_inventory";
    }
    return "unknown";
}

/// @brief Native return convention.
/// @tparam T Owning result type.
template <class T> using Result = std::expected<T, Error>;

/// @brief First rejected input, independent of the lifetime of the submitted study.
/// @details The error of a product factory and of prepare(). It compares equal to an Error
/// exactly when that error is its reason, so a caller that needs only the class of the
/// failure writes `result == std::unexpected(Error::invalid_input)`.
struct PreparationIssue {
    Error reason{};                        ///< Contract that the input violates.
    std::string_view input{};              ///< Input field or group with static storage.
    std::optional<std::uint64_t> object{}; ///< Catalog key when a product is implicated.
    std::optional<Instant> epoch{};        ///< Relevant source time in TAI, when known.

    /// @brief Compare the reason of an issue with an error.
    /// @param issue Rejected input.
    /// @param error Error to compare with the reason.
    /// @return True if the issue was raised for that error.
    [[nodiscard]] friend constexpr bool operator==(const PreparationIssue& issue,
                                                   Error error) noexcept {
        return issue.reason == error;
    }
};

/// @brief Return convention of a product factory and of prepare().
/// @tparam T Owning result type.
template <class T> using Checked = std::expected<T, PreparationIssue>;

/// @brief Study role of an immutable supplied product set.
enum class Role {
    nominal,        ///< Unmodified prediction.
    candidate,      ///< Proposed replacement already propagated.
    dispersion,     ///< Unweighted stress case.
    reconstruction, ///< Measured replacement after execution.
};
/// @brief Explicit dependence choice, with no independence default.
enum class Dependence {
    unknown,     ///< No statistical assumption provided.
    independent, ///< Explicitly independent object errors.
    correlated,  ///< Known cross-object dependence.
};
/// @brief Distinction between a numerical result and an unavailable calculation.
enum class Status {
    computed,                    ///< Numerical result or geometry available.
    reference_only,              ///< External comparison identity only.
    unsupported_method,          ///< No adapter for this source.
    unsupported_dependence,      ///< Independent calculation would be invalid.
    outside_validity,            ///< Validity ended before requested coverage.
    invalid_trajectory,          ///< Supplied track could not be normalized.
    missing_state,               ///< Missing state support.
    missing_covariance,          ///< Missing covariance support.
    invalid_transition,          ///< Rejected boundary or covariance transition.
    unresolved_geometry,         ///< Incomplete geometric classification.
    unresolved_minimum,          ///< No isolated supported minimum.
    rate_failure,                ///< Whole-window integration failed.
    unavailable_plane,           ///< No eligible projected state at this visit.
    calculation_failure,         ///< Native estimator failed.
    missing_velocity_covariance, ///< A full-state calculation received a position marginal.
};
/// @brief What a method actually produced.
using Quantity = methods::Quantity;
/// @brief Ordered request with explicit applicability and workload.
struct Method {
    methods::Request request{};   ///< Registry identity and typed plane options.
    bool required{true};          ///< Failure makes coverage incomplete.
    rates::Options integration{}; ///< Time and surface budgets for an entry count.
    std::optional<pc::CovariancePolicy>
        orbital{}; ///< Explicit orbital covariance transport and policy.
    /// Comparison identity with static storage and no native method. When set, the
    /// request is recorded as reference_only and request.method stays unknown.
    const catalog::Reference* reference{};

    /// @return Registered name of the method or of the reference identity, else empty.
    [[nodiscard]] std::string_view name() const noexcept;
    /// @return Registered revision of the method or of the reference identity, else empty.
    [[nodiscard]] std::string_view revision() const noexcept;
    /// @brief Determine the row scope and quantity of this request before dispatch.
    /// @param source Owned study input.
    /// @return Contract of the registered method, one unavailable attempt for a reference
    /// identity, or no value for a request without a registered identity.
    [[nodiscard]] std::optional<methods::Contract> contract(methods::Source source) const noexcept;
};

/// @brief Archive identity and uncertainty ownership shared by both trajectory formats.
struct ProductMetadata {
    std::uint64_t id{};       ///< Nonzero object key.
    std::uint64_t revision{}; ///< Positive source revision.
    Instant created{};        ///< Time the producer created this revision.
    Instant received{};       ///< Trusted receipt time, inclusive at the cutoff.
    Instant expires{};        ///< First instant this product is no longer valid.
    bool trusted{};           ///< Receipt belongs to the study archive.
    std::optional<schedule::ErrorBounds> error{};   ///< No bound means no certified geometry.
    digest::Hash source{};                          ///< Source bytes or synthetic fixture identity.
    std::vector<trajectory::Boundary> boundaries{}; ///< Original one-sided limits.
    std::string conditioning{};              ///< Orbit determination and conditioning record.
    std::vector<std::string> marginalized{}; ///< Error sources integrated into the covariance.
    std::vector<std::string> perturbed{};    ///< Error sources sampled in this trajectory.
    bool canceled{};                         ///< Unavailable at this cutoff.
};

/// @brief One supplied Cartesian trajectory with its archive metadata.
/// @details Creation checks identity and provenance, and nothing can change the metadata
/// afterward. Preparation rechecks it against the campaign cutoff, UTC schedule and other
/// products.
class Product final {
  public:
    /// @brief Exactly one owned UTC or TAI trajectory.
    using Input = std::variant<io::Oem, trajectory::NativeProduct>;

    /// @brief Bind a UTC trajectory to its archive record.
    /// @param metadata Receipt, revision, source digest and uncertainty owners.
    /// @param oem Decoded OEM with original bytes when available.
    /// @return Owned product, or the first field that fails validation.
    [[nodiscard]] static Checked<Product> from_oem(ProductMetadata metadata, io::Oem oem);

    /// @brief Bind an SI trajectory with TAI epochs to its archive record.
    /// @param metadata Receipt, revision, source digest and uncertainty owners.
    /// @param native Supplied states and covariances.
    /// @return Owned product, or the first field that fails validation.
    [[nodiscard]] static Checked<Product> from_native(ProductMetadata metadata,
                                                      trajectory::NativeProduct native);

    /// @brief Bind the same trajectory to an edited archive record through the same checks.
    /// @param metadata Complete replacement record, usually a copy of metadata() with a change.
    /// @return A new product, or the first field of the edited record that fails validation.
    [[nodiscard]] Checked<Product> rebind(ProductMetadata metadata) const;

    /// @return The archive record that the factory checked.
    [[nodiscard]] const ProductMetadata& metadata() const noexcept { return metadata_; }
    /// @return The checked archive record, for reading one field as `product->id`.
    [[nodiscard]] const ProductMetadata* operator->() const noexcept { return &metadata_; }
    /// @return Original trajectory in its supplied representation.
    [[nodiscard]] const Input& input() const noexcept { return input_; }
    /// @return Object identifier of the selected source.
    [[nodiscard]] const std::string& object_id() const noexcept {
        return std::visit([](const auto& p) -> const std::string& { return p.object_id; }, input_);
    }

  private:
    /// @brief Retain a single source for validation by the named factories.
    /// @param metadata Supplied archive record.
    /// @param input Owned trajectory.
    Product(ProductMetadata metadata, Input input)
        : metadata_(std::move(metadata)), input_(std::move(input)) {}
    ProductMetadata metadata_; ///< Checked archive record. Read through metadata().
    Input input_;              ///< Supplied trajectory, independent of caller storage.
};
/// @brief Distinguish frozen historical studies from planning and measured execution.
enum class Workflow {
    pre_execution,     ///< Proposals and unweighted dispersions only.
    post_execution,    ///< Require evidence for every supplied flown trajectory.
    historical_replay, ///< Only what was known at the recorded cutoff.
};
/// @brief Independent measurement of one command already represented in a reconstructed arc.
struct Execution {
    std::uint64_t object{};     ///< Protected or other spacecraft actually maneuvered.
    std::uint64_t command{};    ///< Nonzero executed command identifier.
    Instant epoch{};            ///< Measured execution time.
    Instant created{};          ///< Time the measurement was produced.
    Instant received{};         ///< Receipt no later than receipt of the reconstructed arc.
    Instant expires{};          ///< First instant the measurement is no longer valid.
    digest::Hash plan{};        ///< Exact proposed maneuver record.
    digest::Hash measurement{}; ///< Independently archived execution measurement.
    bool trusted{};             ///< Archive attests the measurement.
};
/// @brief A sparse replacement of one or more already propagated products.
struct Scenario {
    std::string id{};                     ///< Unique immutable name.
    Role role{};                          ///< Role within the comparison.
    std::string parent{};                 ///< Empty only for the baseline.
    std::vector<Product> overlay{};       ///< Complete replacement arcs by object.
    digest::Hash maneuver_history{};      ///< Modeled history or measurement identity.
    std::optional<Execution> execution{}; ///< Required only for reconstructed products.
};
/// @brief Independently expected object identity in an execution roster.
struct ProductRef {
    std::uint64_t id{};       ///< Catalog object key.
    std::uint64_t revision{}; ///< Required product revision.
    digest::Hash source{};    ///< Expected hash of the supplied product.
};
/// @brief One independently specified outcome, including inherited changes.
struct ExecutionCase {
    std::string id{};                   ///< Required scenario.
    Role role{};                        ///< Nominal, candidate, dispersion or reconstruction.
    std::string parent{};               ///< Required parent identity.
    digest::Hash maneuver_history{};    ///< Expected history for this outcome.
    std::vector<ProductRef> products{}; ///< Full baseline or all effective replacements.
};
/// @brief Required scenarios and products specified independently of the available arcs.
/// @details Enumerate every allowed outcome explicitly. No combination is inferred.
struct ExecutionRoster {
    std::uint64_t protected_id{};       ///< Catalog role under review.
    Instant cutoff{};                   ///< Trusted availability epoch.
    Instant begin{};                    ///< Start of the required prediction window.
    Instant end{};                      ///< End of the required prediction window.
    std::vector<ExecutionCase> cases{}; ///< Nominal and every required alternative.
};
/// @brief Fixed encounter plane specified by position statistics and radius alone.
struct Plane {
    pc::Plane moments{}; ///< Projected position statistics.
    double radius_m{};   ///< Physical radius.
};
/// @brief Comparison of already realized trajectories over one requested time window.
struct Campaign {
    std::vector<Product> catalog{};            ///< Unique baseline objects.
    std::vector<Scenario> scenarios{};         ///< Nominal plus supplied alternatives.
    std::uint64_t protected_id{};              ///< Retained role even for secondary changes.
    Instant cutoff{};                          ///< Information available at this TAI instant.
    trajectory::Request window{};              ///< Original support, model and spacing contract.
    std::vector<io::Offset> offsets{};         ///< Pinned UTC conversions, required for OEMs only.
    std::chrono::year_month_day offsets_end{}; ///< Exclusive coverage limit.
    double radius_m{};                         ///< Combined hard-body radius in meters.
    double screen_m{};                         ///< Screening sphere radius in meters.
    screen::RefinementOptions refinement{};    ///< Explicit geometric work limits.
    Dependence dependence{};                   ///< Required input to statistical calculations.
    std::size_t max_pairs{100000};             ///< Maximum prepared scenario-pair duties.
    std::optional<ExecutionRoster>
        required_executions{};                  ///< Absent for comparison of supplied cases alone.
    Workflow workflow{Workflow::pre_execution}; ///< Historical, proposed or measured workflow.
};
/// @brief An inertial distribution with explicit epoch, axes and common numerical controls.
/// @details Use options.orbit for Hall comparisons. Automatic adoption uses the full selector.
/// Borrowed external samples must be supplied separately as ImportedEvidence.
struct LocalEncounter {
    multistep::Study study{};     ///< Common distribution and time.
    multistep::Options options{}; ///< Analytical controls and optional generated trials.
};
/// @brief Generate trial trajectories independently of any supplied campaign.
struct GeneratedEnsemble {
    std::variant<adapters::Trials, sdmc::Study, simulation::Study>
        plan{}; ///< Exact indexed trial plan.
};
/// @brief Owned archived simulation evidence and independently pinned trial design.
struct ImportedEvidence {
    std::string bytes{};     ///< Complete BFMC source retained through repeated execution.
    bfmc::Request request{}; ///< Independent scope, cutoffs, digest and work limits.
};
/// @brief A request may compare all methods or delegate adoption to the registered selector.
enum class Operation {
    compare,  ///< Preserve each result with no adoption or implicit combination.
    automatic ///< Exactly one multistep request, including the complete stage trace.
};
/// @brief Input kind selects the valid preparation and dispatch rules.
struct StudySpec {
    std::variant<Plane, Campaign, LocalEncounter, GeneratedEnsemble, ImportedEvidence>
        source{};                            ///< Owned input products.
    std::vector<Method> methods{};           ///< Order is significant, repeats allowed.
    methods::Budget budget{128, 0};          ///< Total requests and trial budget.
    Operation operation{Operation::compare}; ///< Explicit comparison or automatic selection.
};
/// @brief One frozen per-scenario, ordered object-pair obligation.
struct Duty {
    std::string scenario{};             ///< Scenario identifier.
    std::string parent{};               ///< Parent identifier, empty for the baseline.
    std::string primary{};              ///< Primary object name.
    std::string secondary{};            ///< Secondary object name.
    std::uint64_t primary_revision{};   ///< Primary product revision.
    std::uint64_t secondary_revision{}; ///< Secondary product revision.
    digest::Hash identity{};            ///< Frozen pair source identity.
    Instant begin{};                    ///< Start of requested coverage in TAI.
    Instant end{};                      ///< End of requested coverage in TAI, including gaps.
};
/// @brief An immutable owning preparation safe to execute after parser destruction.
class PreparedStudy {
  public:
    /// @return Immutable, resolved inputs.
    [[nodiscard]] const StudySpec& spec() const noexcept;
    /// @return Predeclared work independent of estimator outcomes.
    [[nodiscard]] std::span<const Duty> duties() const noexcept;

  private:
    struct Data;
    std::shared_ptr<const Data> data_; ///< Shared frozen products and normalized pair views.
    /// @brief Retain immutable preparation data.
    /// @param data Owning normalized inventory.
    explicit PreparedStudy(std::shared_ptr<const Data> data) : data_(std::move(data)) {}
    friend Checked<PreparedStudy> prepare(StudySpec);
    friend struct Executor;
};
/// @brief Resolve inputs without dispatching estimators or generating trajectories.
/// @param spec Owning study specification.
/// @return Immutable preparation, or the first input that fails validation.
[[nodiscard]] Checked<PreparedStudy> prepare(StudySpec spec);

/// @brief A closed interval of guaranteed interior contact in integer TAI nanoseconds.
struct VisitSupport {
    Instant begin{}; ///< First definite instant after inward rounding.
    Instant end{};   ///< Final definite instant after inward rounding.
};
/// @brief Per-visit evidence, including a possible failure to isolate a unique minimum.
struct Visit {
    Instant begin{};                      ///< Lower TAI bound on entry, rounded outward.
    Instant end{};                        ///< Upper TAI bound on exit, rounded outward.
    bool confirmed{};                     ///< Definite geometric witness exists.
    std::optional<TcaWindow> minimum{};   ///< Unique nominal minimum when established.
    std::optional<VisitSupport> inside{}; ///< Proved contact for unambiguous time matching.
};
/// @brief Geometric coverage independent of the stochastic calculations.
struct Geometry {
    std::size_t duty{};          ///< Index in the frozen inventory.
    Status status{};             ///< Completeness of this pair's geometry.
    std::vector<Visit> visits{}; ///< All retained visits in chronological order.
    std::size_t removed{};       ///< Parent visits with no match in this scenario.
    std::size_t introduced{};    ///< Visits in this scenario with no parent match.
    bool associated{};           ///< False for ambiguous or missing parent coverage.
};
/// @brief Derive a one-to-one visit comparison from two ordered same-pair ledgers.
/// @param[in,out] next Candidate geometry. Existing association counts are reset.
/// @param parent Parent geometry over the same interval. Ambiguous matches retain a hold.
void associate(Geometry& next, const Geometry& parent);

/// @brief Probability for the region specified by the estimating method.
using ::conjkit::CollisionProbability;
/// @brief Mean number of inward crossings over the full observation window.
struct ExpectedEntryCount {
    double value; ///< Nonnegative count, which can exceed one.
    /// @param other Count over the same window.
    /// @return True for equal binary64 counts.
    constexpr bool operator==(const ExpectedEntryCount& other) const noexcept = default;
};
/// @brief Upper limit under the stated model.
struct ProbabilityUpperBound {
    double value; ///< Dimensionless upper limit in [0, 1].
    /// @param other Bound for the same model.
    /// @return True for equal binary64 bounds.
    constexpr bool operator==(const ProbabilityUpperBound& other) const noexcept = default;
};
/// @brief Observed fraction of successful trials.
struct SampleFraction {
    double value; ///< Hits divided by trials.
    /// @param other Fraction of the same trial population.
    /// @return True for equal binary64 fractions.
    constexpr bool operator==(const SampleFraction& other) const noexcept = default;
};
/// @brief Scalar outcomes with their physical meaning intact.
using Measurement =
    std::variant<CollisionProbability, ExpectedEntryCount, ProbabilityUpperBound, SampleFraction>;

/// @brief Local disk diagnostic for one physical event. Use Row::disk_point for native results.
/// @details Archive adapters must validate the event identity before constructing a point.
struct DiskPoint {
    CollisionProbability probability; ///< Local Gaussian disk mass.
    methods::Method method;           ///< Registered circular estimator.
    digest::Hash scope; ///< Same source, ordered pair, visit, radius and conditioning.
};

/// @brief A typed calculation attempt, including an unavailable or failed one.
struct Row {
    std::size_t duty{};                     ///< Index of the pair in the prepared inventory.
    std::size_t ordinal{};                  ///< Index of the method in request order.
    std::optional<std::size_t> visit{};     ///< Local visit index, absent for an entire window.
    std::size_t intervals{};                ///< Number of source intervals in the rate report.
    std::size_t missing{};                  ///< Source intervals without a usable result.
    std::optional<methods::Record> plane{}; ///< Full native estimate and any sampling evidence.
    std::optional<ephemeris_pc::Report> history{}; ///< Original segment diagnostics and support.
    std::shared_ptr<const adapters::Outcome> specialized{}; ///< Lossless non-plane result.
    /// @return Computed for a measurement or successful native result, else the failure.
    [[nodiscard]] Status status() const noexcept;
    /// @return Meaning of a measurement or the requested quantity for an unavailable attempt.
    [[nodiscard]] Quantity quantity() const noexcept;
    /// @return Typed scalar for a successful finite calculation, absent for other outcomes.
    [[nodiscard]] std::optional<Measurement> measurement() const noexcept;
    /// @return A scoped diagnostic only for an available circular probability estimate.
    [[nodiscard]] std::optional<DiskPoint> disk_point() const noexcept;

  private:
    /// @brief A failure, an unavailable request or a method with a native outcome only.
    struct NonScalar {
        Status status;     ///< Attempt disposition.
        Quantity quantity; ///< Requested quantity or native result.
    };
    std::variant<NonScalar, Measurement> result_{
        NonScalar{Status::calculation_failure, Quantity::unavailable}}; ///< Single row outcome.
    digest::Hash scope_{}; ///< Comparison identity for a computed plane point.
    std::optional<methods::Method> disk_method_{}; ///< Original circular method before any edits.
    friend struct Executor;
};

/// @brief Per-execution work counters. Supplied campaigns never generate a new trajectory.
struct Workspace {
    std::size_t geometry_calls{};    ///< Geometry evaluations.
    std::size_t rate_calls{};        ///< Entry-rate evaluations.
    std::size_t plane_calls{};       ///< Local plane evaluations.
    std::uint64_t trials{};          ///< Completed sampling trials.
    std::size_t specialized_calls{}; ///< Typed adapter calls, including numerical failures.
    std::size_t generated_calls{};   ///< Requested trial generation or attempted sampling stages.
    std::size_t imported_calls{};    ///< Archive reads, separate from simulated trials.
    std::size_t pair_views{};        ///< Temporary per-pair views constructed across both stages.
};
/// @brief Transactional destination accepting one completed row.
/// @details A false result aborts execution. The caller publishes only after successful return.
using ResultSink = std::function<bool(const Row&)>;
/// @brief Owned native results. No operational disposition is inferred from point estimates.
struct RunSummary {
    std::vector<Geometry> geometry{}; ///< Exactly one per campaign duty.
    std::vector<Row> rows{};          ///< Ordered attempts.
    std::size_t expected{};           ///< Number of required method attempts.
    std::size_t incomplete{};         ///< Mandatory failures and unresolved geometry or matches.
    /// @brief Check ordered output keys and counters against the separately frozen obligations.
    /// @details This checks inventory integrity. It does not repeat geometry or numerical work.
    /// @param prepared Source of the required pairs and method order.
    /// @return True for a consistent inventory, including a faithfully recorded partial result.
    [[nodiscard]] bool reconciles(const PreparedStudy& prepared) const noexcept;
    /// @return True only when all required methods and coverage succeeded.
    [[nodiscard]] bool complete() const noexcept { return incomplete == 0; }
};
/// @brief Execute the immutable preparation, retaining every failed duty.
/// @param prepared Owner of the input records.
/// @param workspace Separate counters per execution.
/// @param sink Optional transaction writer.
/// @return Owned results or an input-independent transaction error.
[[nodiscard]] Result<RunSummary> execute(const PreparedStudy& prepared, Workspace& workspace,
                                         const ResultSink& sink = {});

/// @brief Reconciled counters for one execution, independent of result storage.
struct StreamSummary {
    std::size_t attempts{};   ///< Rows delivered in duty, method and visit order.
    std::size_t expected{};   ///< Required method attempts, including failures.
    std::size_t incomplete{}; ///< Mandatory failures and unresolved geometry or matches.
    /// @return True when every mandatory calculation and coverage check succeeded.
    [[nodiscard]] bool complete() const noexcept { return incomplete == 0; }
};

/// @brief One output transaction. Implementations own their staging area.
class ResultWriter {
  public:
    virtual ~ResultWriter() = default;
    /// @brief Stage one attempt, including unavailable values. Publish only on commit.
    /// @param row Move any data needed after this call into the writer.
    /// @param visit Local geometric support, valid during the call, or null for nonlocal rows.
    /// @return False to stop execution and discard staged output.
    virtual bool stage(Row&& row, const Visit* visit) = 0;
    /// @brief Publish the reconciled inventory once. Partial runs retain their failure counts.
    /// @param summary Counters checked against the prepared inventory.
    /// @param geometry Ordered coverage, empty for sources without trajectories.
    /// @param work Actual execution counters.
    /// @return True only after publication succeeds.
    virtual bool commit(const StreamSummary& summary, std::vector<Geometry>&& geometry,
                        const Workspace& work) = 0;
    /// @brief Discard any staged output after a rejection, failed check or exception.
    virtual void rollback() noexcept = 0;
};

/// @brief Deliver one row at a time, retaining geometry for visit matching and reconciliation.
/// @param prepared Immutable sources and inventory.
/// @param workspace Work counters reset on entry.
/// @param writer Single-use transaction. Exceptions propagate after rollback.
/// @return Committed counters, a transaction rejection or an inventory error.
[[nodiscard]] Result<StreamSummary> execute_streaming(const PreparedStudy& prepared,
                                                      Workspace& workspace, ResultWriter& writer);

/// @brief Independently authorized numerical evidence and its exact assessment epoch.
/// @details The caller supplies the expected domain separately from the submitted record.
struct Support {
    const evidence::Scope& expected; ///< Requested ordered pair, model and complete time window.
    const evidence::Record& actual;  ///< Separately identified result and provenance.
    Instant as_of;                   ///< Information cutoff for this assessment.
};
/// @brief Diagnostic priority and qualified comparisons for a single event.
struct Comparison {
    Match planning{Match::unknown}; ///< Yes when the lower bound reaches the cut.
    Match post{Match::unknown};     ///< Yes when the upper bound is at or below the cut.
    bool high_point{};              ///< At least one comparable estimate reached the planning cut.
    bool disagreement{}; ///< Comparable estimates occupy opposite sides of the planning cut.
    bool review{true};   ///< Point diagnostics alone or an unresolved threshold decision.
};
/// @brief Compare circular point estimates from a single model and event.
/// @param cut Inclusive probability threshold in (0, 1].
/// @param points Nonempty set of scoped disk probabilities.
/// @return Point diagnostics with unknown planning and post-execution decisions, or an error
/// for invalid values, noncircular methods or mismatched scope.
[[nodiscard]] Result<Comparison> assess(CollisionProbability cut,
                                        std::span<const DiskPoint> points) noexcept;

/// @brief Test an independent overlap enclosure against both inclusive thresholds.
/// @param cut Probability threshold in (0, 1].
/// @param support Requested domain and submitted evidence at the assessment epoch.
/// @return Qualified decisions only for current evidence matching the exact request.
[[nodiscard]] Result<Comparison> assess(CollisionProbability cut, Support support) noexcept;

/// @brief Frozen numerical criterion after checking method, revision, quantity and scope.
struct Reference {
    double expected; ///< Independently established target value.
    double absolute; ///< Absolute tolerance.
    double relative; ///< Relative tolerance against the absolute target magnitude.
    bool strict{};   ///< Exclude equality at the tolerance boundary.
};
/// @brief Numeric verification result including the applied bound.
struct Verification {
    double tolerance; ///< Maximum of the two declared tolerance terms.
    bool passed;      ///< False for an absent or out-of-tolerance result.
};
/// @brief Apply a frozen numerical reference without calling the estimator.
/// @param actual Computed value, absent on failure.
/// @param reference Declared finite value and nonnegative tolerances.
/// @return Comparison result or an error for invalid inputs.
[[nodiscard]] Result<Verification> verify(std::optional<double> actual,
                                          Reference reference) noexcept;
} // namespace conjkit::study
