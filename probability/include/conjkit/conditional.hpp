/**
 * @file conditional.hpp
 * @brief Checked relative covariance and exhaustive conditional collision estimates.
 * @author Watson
 */
#pragma once

#include <conjkit/digest.hpp>
#include <conjkit/uncertainty.hpp>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

/// @brief Ground calculations for one externally justified conditional model.
namespace conjkit::conditional {

/// @brief Validate common axes and epoch before calling the joint covariance solver.
/// @param primary Absolute position and velocity distribution in SI units.
/// @param secondary Other object in the same inertial frame at the same TAI instant.
/// @param model Explicit independence or a supplied primary-row cross block in these axes.
/// @return Relative distribution or the original joint, frame, epoch or conditioning error.
[[nodiscard]] std::expected<rates::Gaussian, uncertainty::Failure>
relative(const uncertainty::State& primary, const uncertainty::State& secondary,
         const uncertainty::Dependence& model) noexcept;

/// @brief Declared object dependence already used in the conditional probabilities.
enum class Dependence {
    unknown,     ///< Insufficient information to aggregate.
    independent, ///< Object errors were explicitly modeled as independent.
    joint        ///< Each case used a supplied joint model.
};

/// @brief Partition of source identifiers into mutually disjoint representations.
struct Ownership {
    Instant epoch;                         ///< Conditioning epoch, in TAI.
    std::string determination;             ///< Orbit determination source identity.
    std::string burn;                      ///< Burn already represented in each case trajectory.
    Dependence dependence{};               ///< Dependence used by the conditional calculations.
    std::vector<std::string> residual;     ///< Sources represented by within-case residual errors.
    std::vector<std::string> marginalized; ///< Sources already integrated out within each case.
    std::vector<std::string> perturbed;    ///< Sources varied by the outer discrete cases.
    /// @brief Compare the entire declared partition in its frozen order.
    friend bool operator==(const Ownership&, const Ownership&) = default;
};

/// @brief One collision event shared by all branches of a single plan.
struct Event {
    std::uint64_t primary;   ///< Nonzero primary identifier.
    std::uint64_t secondary; ///< Nonzero, distinct secondary identifier.
    Instant begin;           ///< First instant of the shared event.
    Instant end;             ///< Last instant, equal to begin for an instantaneous event.
    std::string plan;        ///< Common candidate. Alternative plans cannot be mixed.
    digest::Hash definition; ///< Identity of predicate, shape, axes, scope and conditioning model.
    Ownership ownership;     ///< Exactly one representation per declared uncertainty source.
    /// @brief Compare the ordered roles, time, predicate and all conditioning fields.
    friend bool operator==(const Event&, const Event&) = default;
};

/// @brief One required mutually exclusive branch of the externally specified law.
struct Member {
    std::string id;      ///< Unique stable branch identifier.
    std::uint64_t mass;  ///< Positive numerator over the common denominator.
    digest::Hash source; ///< Frozen case lineage, including its actual trajectory and covariance.
    double offset_m;     ///< Conditional mean on one common displacement axis, in meters.
    double variance_m2;  ///< Conditional variance along that axis, in square meters.
};

/// @brief Expected population independent of the returned calculations.
/// @details The caller must establish mutual exclusion, coverage and scientific validity
/// of these weights. A digest identifies the justification but cannot prove it.
struct Design {
    Event event;                ///< Requested probability event.
    digest::Hash justification; ///< External evidence for weights and population definition.
    bool exhaustive{};          ///< Caller attests coverage of all mutually exclusive branches.
    std::uint64_t denominator;  ///< Must equal the exact sum of all required positive masses.
    std::vector<Member> roster; ///< Independent required inventory in stable summation order.
};

/// @brief Only a conditional branch can carry probability mass in this operation.
enum class Role {
    unspecified,   ///< Origin not established.
    conditional,   ///< A branch of the specified law.
    plan,          ///< A distinct proposed action.
    stress,        ///< An unweighted sensitivity test.
    reconstruction ///< A post-execution observation.
};

/// @brief One previously evaluated conditional outcome.
struct Case {
    std::string id;      ///< Exact branch in the required population.
    digest::Hash source; ///< Lineage of the evaluated inputs.
    Event event;         ///< Event actually evaluated.
    Role role{};         ///< No implicit probability weight for a stress case.
    std::optional<double>
        pc; ///< Conditional collision probability. Counts and bounds are excluded.
};

/// @brief Mixture probability and descriptive moments without a Gaussian approximation.
struct Estimate {
    double pc;          ///< Sum of the conditional probabilities times their justified weights.
    double mean_m;      ///< Expected axial displacement.
    double within_m2;   ///< Mean of the conditional variances.
    double between_m2;  ///< Variance of the conditional means.
    double variance_m2; ///< Total axial variance.
};

/// @brief Failure before any mixture estimate can be returned.
enum class Error {
    unjustified,         ///< Missing weight evidence or missing exhaustiveness assertion.
    event,               ///< Invalid or inconsistent event, role identities, epoch or plan.
    invalid_ownership,   ///< Incomplete conditioning, unknown dependence or invalid component.
    duplicate_ownership, ///< Repeated component within or across uncertainty representations.
    weights,             ///< Zero mass, overflow or sum differs from the declared denominator.
    inventory,           ///< Absent, duplicate or unexpected branch.
    wrong_role,          ///< A proposal, stress case or reconstruction was supplied as a branch.
    lineage,             ///< Missing or substituted case provenance.
    unavailable,         ///< At least one conditional probability was unavailable.
    probability,         ///< A conditional probability is outside its finite range.
    moments,             ///< Invalid axial offset or within-case variance.
    numerical            ///< Arithmetic range prevents a reliable aggregate.
};

/// @brief Name a conditional failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::unjustified:
        return "unjustified";
    case Error::event:
        return "event";
    case Error::invalid_ownership:
        return "invalid_ownership";
    case Error::duplicate_ownership:
        return "duplicate_ownership";
    case Error::weights:
        return "weights";
    case Error::inventory:
        return "inventory";
    case Error::wrong_role:
        return "wrong_role";
    case Error::lineage:
        return "lineage";
    case Error::unavailable:
        return "unavailable";
    case Error::probability:
        return "probability";
    case Error::moments:
        return "moments";
    case Error::numerical:
        return "numerical";
    }
    return "unknown";
}

/// @brief Combine previously computed conditional probabilities in frozen roster order.
/// @param design Independent, exhaustive branch law for one event and one plan.
/// @param cases Exactly one evaluated outcome per member, in any order.
/// @return Checked moments and probability, or a failure without a partial estimate.
[[nodiscard]] std::expected<Estimate, Error> mix(const Design& design, std::span<const Case> cases);

} // namespace conjkit::conditional
