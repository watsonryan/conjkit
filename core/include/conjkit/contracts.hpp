/**
 * @file contracts.hpp
 * @brief Checked measurements, TAI epochs and observation evidence for reporting.
 * @author Watson
 */
#pragma once

#include <conjkit/profiles.hpp>
#include <conjkit/time.hpp>
#include <conjkit/units.hpp>

#include <cstdint>
#include <optional>

namespace conjkit {

/// Outcome of comparing the available evidence with a rule.
enum class Match : std::uint8_t {
    unknown, ///< Missing evidence or an interval spanning a decision boundary.
    no,      ///< At least one required comparison fails.
    yes      ///< All required comparisons pass.
};

/**
 * @brief Identity, revision and observed delivery evidence in the host archive.
 *
 * The host owns original message bytes, source identifiers and revision history.
 * An unset delivery flag indicates no recorded receipt.
 */
struct ProviderObservation {
    std::uint64_t primary{};              ///< Nonzero archive key for the protected object.
    std::uint64_t secondary{};            ///< Nonzero key for the other object.
    std::uint64_t message_id{};           ///< Nonzero archive key for the source message.
    std::uint32_t revision{};             ///< Revision of this message in the archive.
    std::optional<Instant> created_at{};  ///< Provider creation time in TAI, if known.
    std::optional<Instant> received_at{}; ///< Local receipt time in TAI, if known.
    bool cdm_received{};                  ///< Receipt of a Conjunction Data Message was recorded.
    bool can_received{}; ///< Receipt of a Close Approach Notification was recorded.
    bool canceled{};     ///< A cancellation was recorded for this revision.
};

/// Geometric eligibility recorded by the upstream screening process.
struct ScreenEvidence {
    ReportingProfile profile;       ///< Profile under which the screening was performed.
    Match eligible{Match::unknown}; ///< Whether the event satisfies that screen.
};

/// Typed provider observation and optional measurements used in reporting replay.
struct ProviderEvent {
    ProviderObservation observation{};      ///< Observed identity and delivery history.
    std::optional<ScreenEvidence> screen{}; ///< Eligibility evidence, if available.
    std::optional<Instant> screened_at{};   ///< Source screening epoch in TAI.
    std::optional<TcaWindow> tca{};         ///< Possible times of closest approach.
    std::optional<MissMeters> miss{};       ///< Overall miss distance in meters.
    std::optional<Probability> pc{};        ///< Dimensionless collision probability.
};

} // namespace conjkit
