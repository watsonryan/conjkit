/**
 * @file near_earth.hpp
 * @brief Conditional replay of routine and emergency reporting criteria.
 * @author Watson
 */
#pragma once

#include <conjkit/contracts.hpp>

namespace conjkit {

/// Temporal relationship of the TCA window to the provider screening epoch.
enum class TimeState : std::uint8_t {
    unavailable,      ///< The screening epoch or TCA window is missing.
    past,             ///< Every possible TCA precedes the screening epoch.
    overlaps_epoch,   ///< The window starts before screening and extends to or beyond it.
    at_or_after_epoch ///< Every possible TCA occurs at or after screening.
};

/// Bit mask identifying which reporting conditions failed or remain unresolved.
enum class Reason : std::uint8_t {
    none = 0,        ///< No conditions in this mask.
    eligibility = 1, ///< Upstream screen eligibility.
    time = 2,        ///< Remaining time from screening to closest approach.
    distance = 4,    ///< Overall miss distance.
    pc = 8           ///< Probability of collision.
};

/**
 * @brief Combine independent reporting reason masks.
 * @param a First set of reasons.
 * @param b Second set of reasons.
 * @return Union of both sets.
 */
[[nodiscard]] constexpr Reason operator|(Reason a, Reason b) noexcept {
    return static_cast<Reason>(static_cast<unsigned>(a) | static_cast<unsigned>(b));
}

/**
 * @brief Check whether a mask contains a reporting reason.
 * @param mask Failed or unresolved conditions from a decision.
 * @param bit Reason or combination of reasons to test.
 * @return True if any requested bit occurs in the mask.
 */
[[nodiscard]] constexpr bool has_reason(Reason mask, Reason bit) noexcept {
    return (static_cast<unsigned>(mask) & static_cast<unsigned>(bit)) != 0;
}

/// Result for one reporting product. A definite failure takes priority over uncertainty.
struct Decision {
    Match match{Match::unknown}; ///< Combined outcome of the required conditions.
    Reason failed{};             ///< Conditions that definitely fail.
    Reason unresolved{};         ///< Missing or inconclusive required comparisons.
};

/// Independent reporting decisions with their common profile and time basis.
struct ReportingResult {
    ReportingProfile profile; ///< Applied criteria and source.
    TimeState time{};         ///< Relation of the TCA window to screening.
    Decision routine;         ///< Routine Conjunction Data Message criteria.
    Decision emergency;       ///< Emergency message and Close Approach Notification criteria.
};

/// Replay of public reporting criteria for an upstream screening result.
namespace reporting {
/**
 * @brief Evaluate the routine and emergency near-Earth reporting criteria.
 * @param event Provider evidence with a known identity and optional screening data.
 * @param profile Explicit revision, service and source for this replay.
 * @return Two decisions, or a fault for unsupported or inconsistent inputs or time overflow.
 * @note Missing evidence can yield Match::unknown. Replay leaves observed notifications
 * unchanged. Neither reporting outcome authorizes an operational action.
 */
[[nodiscard]] Result<ReportingResult> replay(const ProviderEvent& event,
                                             const ReportingProfile& profile) noexcept;
} // namespace reporting
} // namespace conjkit
