/**
 * @file bounded.hpp
 * @brief Allocation-free replay cycles with explicit snapshots and clock failure handling.
 * @author Watson
 */
#pragma once
#include <conjkit/reporting/near_earth.hpp>
#include <array>
#include <span>

namespace conjkit::reporting {
/// @brief Supported profile set for the restricted replay loop.
inline constexpr std::array profiles{
    ReportingProfile::near_earth_v17(Service::basic, Source::hac),
    ReportingProfile::near_earth_v17(Service::basic, Source::owner_ephemeris),
    ReportingProfile::near_earth_v17(Service::advanced, Source::hac),
    ReportingProfile::near_earth_v17(Service::advanced, Source::owner_ephemeris)};
/// @brief Hard upper bound on events admitted per call.
inline constexpr std::size_t max_cycle = 64;
/// @brief An immutable reporting request, already decoded and validated on the host.
struct Job {
    ProviderEvent event;      ///< Original event including recorded delivery.
    ReportingProfile profile; ///< Requested reporting row.
};
/// @brief Identity and next event in a stable input snapshot.
struct Slice {
    std::uint64_t snapshot; ///< Nonzero ID assigned by the caller.
    std::size_t offset;     ///< Index of the next unprocessed job.
};
/// @brief Work allowance and independent monotone clock in device ticks.
struct Budget {
    std::size_t limit;      ///< Maximum events in this cycle, between one and max_cycle.
    std::uint64_t deadline; ///< Exclusive nonwrapping absolute tick deadline.
    void* context;          ///< Opaque clock argument.
    std::uint64_t (*ticks)(void*) noexcept; ///< Bounded nonthrowing monotonic hardware reader.
};
/// @brief Outcome for exactly one admitted job.
struct Row {
    std::uint64_t index{};             ///< Absolute job index in the snapshot.
    ProviderObservation observation{}; ///< Receipt preserved even on errors.
    ReportingProfile requested{};      ///< Requested profile even when the row is invalid.
    Result<ReportingResult> decision{
        std::unexpected(Fault::unsupported_profile)}; ///< Independent replay.
    bool review{true}; ///< Positive delivery, uncertainty, match or fault warrants attention.
};
/// @brief Why replay stopped at this precise cursor.
enum class Stop : std::uint8_t {
    done,     ///< All input rows accounted for.
    quantum,  ///< Reached the work allowance.
    capacity, ///< Output span filled.
    deadline, ///< Deadline reached before admission or publication.
    clock,    ///< Observed a backward tick during a cycle.
    budget,   ///< Invalid limit or missing tick source.
    snapshot, ///< Snapshot identity absent or changed.
    cursor    ///< Resume offset exceeds input extent.
};
/// @brief Accounting for a single contiguous prefix of the pending jobs.
struct Cycle {
    Slice next;           ///< Resume only with this unchanged snapshot.
    Stop stop;            ///< Completion or the first limiting condition.
    std::size_t used{};   ///< Initialized prefix of the output.
    std::size_t faults{}; ///< Published rows with replay errors.
    bool review{true};    ///< Retain partial or uncertain work for follow-up.
};
/// @brief Execute one bounded reporting cycle without allocation.
/// @param jobs Immutable input, disjoint from output.
/// @param snapshot Identity of this exact input buffer and order.
/// @param start Resume cursor or zero offset for the initial cycle.
/// @param output Caller-owned publication buffer.
/// @param budget Fixed work allowance and clock. No probing outside the call.
/// @return Per-cycle results. Any incomplete suffix remains pending for review.
[[nodiscard]] Cycle cycle(std::span<const Job> jobs, std::uint64_t snapshot, Slice start,
                          std::span<Row> output, Budget budget) noexcept;
/// @brief Canonical 48-byte row trace for cross-build comparison.
/// @param row Published job result.
/// @return Big-endian identity, receipt flags, typed status, profile and both decisions.
[[nodiscard]] std::array<std::uint8_t, 48> wire(const Row& row) noexcept;
} // namespace conjkit::reporting
