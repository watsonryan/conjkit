/**
 * @file evidence.hpp
 * @brief Record the requested and evaluated domains of each probability result.
 * @author Watson
 */
#pragma once
#include <conjkit/assessment.hpp>
#include <conjkit/sequence.hpp>
#include <variant>

/// @brief Checks on probability evidence used for assessment and review.
namespace conjkit::evidence {
/// @brief Record schema. A previous untyped probability never implies a numerical bound.
inline constexpr unsigned schema = 3;
/// @brief Physical predicate used by the stage.
using Predicate = sequence::Predicate;
/// @brief Quantity represented by a record.
using Quantity = sequence::Quantity;
/// @brief Ordered event, model, method and time support.
using Scope = sequence::Domain;
/// @brief A request frozen before the calculation.
using RequestedDomain = sequence::RequestedDomain;
/// @brief Scope actually supplied by a calculation.
using EvaluatedDomain = sequence::EvaluatedDomain;
/// @brief Origin of the calculation, independent of the evidence class.
enum class Source {
    local,       ///< Native estimate.
    independent, ///< Separately established support.
    provider,    ///< Delivered observation.
    reference    ///< Research comparison only.
};
/// @brief Whether the result applies to the requested study.
enum class Status {
    unavailable, ///< Required support missing.
    review,      ///< Numerical or modeling questions remain.
    applicable   ///< Scope and model have been independently checked.
};
/// @brief Missing, unsupported or failed estimate.
struct Unavailable {};
/// @brief Scalar for escalation only.
struct Point {
    double pc; ///< Local estimate.
};
/// @brief Fixed sample with marginal one-sided confidence limits.
struct Statistical {
    sampling::Counts counts; ///< Trials and hits.
    sampling::Limits limits; ///< Tail convention and marginal confidence.
};
/// @brief Conditional bound on entries using a modeled expected count.
struct ModelUpper {
    double upper; ///< Conditional on the specified model.
};
/// @brief Reference diagnostic with no decision authority.
struct Proxy {
    double value; ///< Value retained for investigation.
};
/// @brief Expected inward crossings and an optional conditional probability of entry.
struct Entries {
    double expected;                      ///< Nonnegative expected number of entries.
    std::optional<double> conditional_pc; ///< Optional assumed entry probability.
};
/// @brief Distinct probability interpretations. Only an independently qualified enclosure
/// can establish a negative comparison under this policy.
using Value = std::variant<Unavailable, Point, Enclosure, Statistical, ModelUpper, Proxy, Entries>;
/// @brief One selector stage, including unsuccessful or prevented work.
struct Attempt {
    sequence::Stage stage;                      ///< Method family.
    sequence::State state;                      ///< Execution state.
    bool attempted;                             ///< A provider was requested.
    std::optional<EvaluatedDomain> evaluated{}; ///< Independent stage domain if available.
};
/// @brief One result with an exclusive validity limit.
struct Record {
    Scope scope;                         ///< Actual supported domain.
    Instant received;                    ///< First availability.
    Instant expires;                     ///< First invalid instant.
    digest::Hash provenance;             ///< Calculation or observation identity.
    Source source;                       ///< Delivery class.
    Status status;                       ///< Applicability flags.
    Value value;                         ///< Typed probability evidence.
    std::optional<double> nc{};          ///< Expected entries, never treated as a probability.
    unsigned version{schema};            ///< Reject unversioned or legacy scalar imports.
    std::optional<Instant> created{};    ///< Producer creation time for received evidence.
    std::optional<Instant> calculated{}; ///< Completion time for local calculations.
    bool retrospective{};                ///< Derived from frozen inputs after the receipt cutoff.
    std::optional<RequestedDomain> requested{}; ///< Separate from the actual scope.
    std::vector<sequence::Reason> reasons{};    ///< Attempted stages and applicability history.
    std::optional<rates::Probability> interpretation{}; ///< Model for entry probability.
    std::optional<ModelUpper> entry_upper{}; ///< Model estimate from Nc alone, never overlap.
    std::vector<Attempt> attempts{};         ///< Every stage in selector order.
    sequence::Code adopted{};                ///< Public selection, including substitution codes.
};
/// @brief Record the selected result, its assumptions and the stages attempted.
/// @param expected Requested study. Only the adopted stage may supply the actual domain.
/// @param trace Completed selector record, including failed stages.
/// @param available Time of availability.
/// @param expires Exclusive validity limit.
/// @param provenance Study identity.
/// @return Point, conditional count, sample or unavailable evidence.
[[nodiscard]] Record from_trace(const Scope& expected, const sequence::Trace& trace,
                                Instant available, Instant expires, digest::Hash provenance);
/// @brief Require an exact, applicable evidence match including method and provenance.
/// @param expected Independently constructed request.
/// @param result Submitted result.
/// @param now Information cutoff.
/// @return True when the result applies to the exact request at the cutoff.
[[nodiscard]] bool matches(const RequestedDomain& expected, const Record& result,
                           Instant now) noexcept;
/// @brief Serialize both scopes and typed evidence as a versioned JSON object.
/// @param record Complete evidence record.
/// @return JSON with signed integer times and trial counts preserved as decimal strings.
[[nodiscard]] std::string encode(const Record& record);
/// @brief Check the scope and strength of one submitted numerical enclosure.
/// @param expected Independently established request.
/// @param result Submitted evidence.
/// @param now Review cutoff.
/// @return An applicable enclosure, or no value if the evidence cannot establish a bound.
[[nodiscard]] std::optional<Enclosure> bound(const Scope& expected, const Record& result,
                                             Instant now) noexcept;
/// @brief Compare an inclusive post-maneuver upper limit.
/// @param expected Independently established request.
/// @param result Submitted evidence.
/// @param limit Maximum allowed probability.
/// @param now Review cutoff.
/// @return Three-way determination under the enclosure.
[[nodiscard]] Match post(const Scope& expected, const Record& result, double limit,
                         Instant now) noexcept;
/// @brief Evaluate a study while preserving provider alerts and geometry.
/// @param context Independent workflow, coverage and geometry. Local probability is replaced.
/// @param expected Independently established request.
/// @param result Submitted evidence.
/// @param policy Local threshold.
/// @param now Review cutoff.
/// @return Explicit assessment or policy error.
[[nodiscard]] std::expected<assessment::Assessment, assessment::Error>
assess(assessment::Evidence context, const Scope& expected, const Record& result,
       assessment::Policy policy, Instant now) noexcept;
} // namespace conjkit::evidence
