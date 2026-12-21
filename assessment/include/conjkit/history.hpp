/**
 * @file history.hpp
 * @brief Replay provider messages at a receipt cutoff and match them to local minima.
 * @author Watson
 */
#pragma once

#include <conjkit/reporting/near_earth.hpp>
#include <span>
#include <string_view>
#include <vector>

/// @brief Provider history with a separate reporting result for each receipt.
namespace conjkit::history {
/// @brief Identity of one local minimum in a fixed source snapshot.
struct EventKey {
    std::uint64_t primary;   ///< Protected object ID.
    std::uint64_t secondary; ///< Other object ID.
    std::uint64_t source;    ///< Local trajectory source ID.
    std::uint64_t snapshot;  ///< Immutable local snapshot ID.
    std::uint64_t minimum;   ///< Encounter index within this pair and snapshot, starting at zero.
    /**
     * @brief Order identities without comparing geometry.
     * @param a First local identity.
     * @param b Second local identity.
     * @return Lexicographic field ordering.
     */
    friend auto operator<=>(const EventKey& a, const EventKey& b) = default;
};

/// @brief One local minimum with its own closed time bracket.
struct Local {
    EventKey key;                     ///< Stable encounter identity.
    TcaWindow tca;                    ///< Inclusive TAI interval.
    std::optional<MissMeters> miss{}; ///< Overall miss in meters, if available.
};

/// @brief Archive record with its own upstream profile and original delivery flags.
struct Receipt {
    std::uint64_t archive_id; ///< Stable key into the caller's original evidence archive.
    std::uint64_t provider;   ///< Namespace for message IDs and revisions.
    ProviderEvent event;      ///< Original provider observation and evidence.
    ReportingProfile profile; ///< Requested replay profile for this record.
    std::optional<Instant> valid_until{}; ///< Exclusive TAI expiration, if supplied.
};

/// @brief Explicit time cutoff and inclusive agreement limits.
struct Query {
    Instant cutoff;                 ///< Last admissible receipt instant in TAI.
    std::uint64_t time_ns;          ///< Maximum absolute TCA difference in nanoseconds.
    std::optional<double> miss_m{}; ///< Maximum absolute miss difference in meters when enabled.
};

/// @brief Relationship to the supplied local inventory.
enum class Association {
    none,            ///< No local minimum can agree.
    unique,          ///< Exactly one possible minimum and all required bounds agree.
    uncertain,       ///< One possible minimum with incomplete or straddling evidence.
    ambiguous,       ///< Multiple possible minima, even if one agrees definitely.
    invalid_identity ///< Missing message, provider or object identity, or self-pair.
};

/// @brief One possible local counterpart. A definite mismatch is never included.
struct Candidate {
    EventKey key; ///< Separate identity retained even for coincident times.
    Match time;   ///< Agreement for all possible TCAs, or unknown.
    Match miss;   ///< Agreement for all bounded misses, unknown, or yes when disabled.
};

/// @brief Independent result for one known, in-scope receipt.
struct Row {
    Receipt receipt;                   ///< Owning copy of the unmodified evidence.
    Result<ReportingResult> reporting; ///< Replay decisions or the individual reporting fault.
    Association association;           ///< Cardinality and certainty of the possible links.
    std::vector<Candidate> candidates; ///< Possible counterparts in key order.
    bool duplicate{};                  ///< Same revision and content received more than once.
    bool conflict{};                   ///< Same revision has differing content.
    bool superseded{};                 ///< A higher revision is visible at the cutoff.
    bool late{};                       ///< A higher revision arrived strictly earlier.
    bool expired{};                    ///< Supplied exclusive validity ended by the cutoff.
    bool inconsistent_time{};          ///< Creation or screening time follows receipt.
    Instant effective_receipt{}; ///< First delivery of this exact revision, including duplicates.
    Instant cutoff{};            ///< Last instant observable in this replay.
    std::optional<Instant>
        inactive_since{}; ///< Earlier of expiration or delivery of a newer revision.
    /// @brief Test whether a response could be credited to this delivery at the given time.
    /// @param at Action instant on the same TAI axis.
    /// @return True from first receipt through the cutoff, strictly before any invalidation.
    ///         Conflicts, inconsistent timestamps and cancellations disqualify the record.
    [[nodiscard]] bool active_at(Instant at) const noexcept {
        return !inconsistent_time && !conflict && !receipt.event.observation.canceled &&
               receipt.event.observation.received_at && effective_receipt <= at && at <= cutoff &&
               (!inactive_since || at < *inactive_since);
    }
    /// @brief Check revision and supplied validity independently of delivery flags.
    /// @return True if superseded or explicitly expired at the cutoff.
    [[nodiscard]] bool stale() const noexcept { return superseded || expired; }
};

/// @brief Receipts visible at the cutoff and separate keys for undated records.
struct History {
    Query query;           ///< Applied receipt cutoff and association limits.
    std::vector<Row> rows; ///< Known receipts in deterministic chronological order.
    std::vector<std::uint64_t> unknown_receipt; ///< Sorted archive keys without receipt timestamps.
};

/// @brief Structural errors in comparison settings or local inventory.
enum class Error {
    invalid_limit, ///< Miss tolerance must be finite and nonnegative.
    invalid_local, ///< Missing local identity or self-pair.
    duplicate_key  ///< A local encounter identity was reused.
};

/// @brief Name a history failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_limit:
        return "invalid_limit";
    case Error::invalid_local:
        return "invalid_local";
    case Error::duplicate_key:
        return "duplicate_key";
    }
    return "unknown";
}

/**
 * @brief Replay each available receipt and find all possible local counterparts.
 * @param receipts Archive records with immutable evidence as received.
 * @param local Local minima independently available at the cutoff.
 * @param query Inclusive TAI cutoff and agreement limits in nanoseconds and meters.
 * @return Ordered history or a structural input error. Replay faults stay on their rows.
 */
[[nodiscard]] std::expected<History, Error> replay(std::span<const Receipt> receipts,
                                                   std::span<const Local> local, Query query);
} // namespace conjkit::history
