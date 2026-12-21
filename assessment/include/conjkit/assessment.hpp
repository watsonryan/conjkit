/**
 * @file assessment.hpp
 * @brief Prioritize local review using explicit risk evidence, coverage and time limits.
 * @author Watson
 */
#pragma once

#include <conjkit/contracts.hpp>

#include <string_view>

/// @brief Study-only prioritization, without maneuver authorization.
namespace conjkit::assessment {

/// @brief Locally selected inclusive binary64 comparison for a single analysis version.
struct Policy {
    double planning_pc; ///< Positive threshold at or below one.
};

/// @brief Evidence for a single event, kept separate from provider reporting predicates.
struct Evidence {
    std::optional<Probability>
        pc{}; ///< Validated probability bounds or a diagnostic point estimate.
    std::optional<MissMeters> miss{}; ///< Enclosure of overall miss at closest approach.
    std::optional<MissMeters>
        radius{};              ///< Enclosure of strictly positive combined hard-body radius.
    bool observed_emergency{}; ///< Actual emergency notification, independent of replay.
    bool coverage_complete{};  ///< Required domains, models and inputs accounted for by the caller.
    std::optional<Instant> valid_until{}; ///< Exclusive expiration of supporting data.
    std::optional<Instant> review_by{};   ///< First instant at which review is overdue.
};

/// @brief Human follow-up priority. No value authorizes an operational action.
enum class Priority {
    monitor, ///< Retain for subsequent updates.
    review,  ///< Obtain missing evidence or resolve uncertainty.
    plan     ///< Escalate for planning review.
};

/// @brief Record both comparisons and independent urgency factors.
struct Assessment {
    Priority priority;       ///< Recommended review queue.
    Match probability;       ///< Comparison of enclosed Pc with the inclusive lower limit.
    Match overlap;           ///< Comparison of miss bounds with the inclusive contact radius.
    bool high_estimate;      ///< A point estimate reached the binary64 threshold.
    bool possible_overlap;   ///< Available bounds permit contact.
    bool observed_emergency; ///< Recorded provider alert regardless of local comparisons.
    bool incomplete;         ///< Coverage has a gap.
    bool stale;              ///< Validity expired or unavailable.
    bool overdue;            ///< The review deadline has been reached.
    bool unknown_deadline;   ///< No review deadline is available.
};

/// @brief Input errors in a study policy or geometry model.
enum class Error {
    invalid_policy,    ///< Probability comparison is outside (0,1] or nonfinite.
    invalid_radius = 3 ///< Combined radius bounds include zero.
};

/// @brief Name an assessment failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_policy:
        return "invalid_policy";
    case Error::invalid_radius:
        return "invalid_radius";
    }
    return "unknown";
}

/**
 * @brief Prioritize an event without applying the provider's time or distance cuts.
 * @param evidence Model bounds and independently recorded coverage and delivery status.
 * @param policy Local study rule, independent of reporting profiles.
 * @param now Current TAI instant.
 * @return A priority and its evidence or an input error requiring review.
 * @note Only enclosures may establish a negative comparison. A received decimal,
 * missing field or low point estimate cannot support a negative assessment.
 * Positive escalation uses the decimal rounded once to binary64 under round-to-nearest.
 * Provider reporting comparisons retain their separate exact decimal semantics.
 */
[[nodiscard]] std::expected<Assessment, Error> evaluate(const Evidence& evidence, Policy policy,
                                                        Instant now) noexcept;
} // namespace conjkit::assessment
