/**
 * @file assessment.hpp
 * @brief Prioritize local review using explicit risk evidence, coverage and time limits.
 * @author Watson
 */
#pragma once

#include <conjkit/contracts.hpp>

#include <chrono>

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
    invalid_policy, ///< Probability comparison is outside (0,1] or nonfinite.
    invalid_margin, ///< A backward scheduling duration is negative.
    time_overflow,  ///< The review deadline precedes the representable time range.
    invalid_radius  ///< Combined radius bounds include zero.
};

/// @brief Serial time allowances supplied for one planning review.
struct Margins {
    std::chrono::nanoseconds propagation;  ///< Update trajectories.
    std::chrono::nanoseconds trade;        ///< Compare candidate options.
    std::chrono::nanoseconds screening;    ///< Screen candidates and dispersions.
    std::chrono::nanoseconds coordination; ///< Exchange decisions with partners.
    std::chrono::nanoseconds uplink;       ///< Reserve the communications window.
    std::chrono::nanoseconds execution;    ///< Allow for execution uncertainty.
};

/**
 * @brief Schedule a review backward from the last feasible burn.
 * @param latest Latest feasible burn instant supplied by the mission.
 * @param margins Six explicit nonnegative durations. Zero consumes no time.
 * @return Review deadline for Evidence::review_by, or a scheduling error.
 * @note Reaching the deadline triggers planning review. The caller owns burn feasibility.
 */
[[nodiscard]] std::expected<Instant, Error> review_deadline(Instant latest,
                                                            Margins margins) noexcept;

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
