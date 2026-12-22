/**
 * @file near_earth.cpp
 * @brief Evaluate source eligibility, time, miss distance and probability for each rule.
 * @author Watson
 */
#include <conjkit/reporting/bounded.hpp>
#include <conjkit/errors.hpp>

namespace conjkit::reporting {
namespace {

using enum Match;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53 &&
              sizeof(double) == 8);

/// One reporting day in nanoseconds, using 86,400 SI seconds.
constexpr std::int64_t day_ns = 86'400'000'000'000;

/**
 * @brief Compute a signed duration after checking for subtraction overflow.
 * @param end Possible TCA in TAI.
 * @param start Source screening epoch in TAI.
 * @return Elapsed nanoseconds or Fault::time_overflow.
 */
Result<std::int64_t> elapsed_ns(Instant end, Instant start) noexcept {
    using limits = std::numeric_limits<std::int64_t>;
    if ((start.tai_ns > 0 && end.tai_ns < limits::min() + start.tai_ns) ||
        (start.tai_ns < 0 && end.tai_ns > limits::max() + start.tai_ns))
        return std::unexpected(Fault::time_overflow);
    return end.tai_ns - start.tai_ns;
}

/// Signed duration range from the screening epoch to the TCA window.
struct Lead {
    TimeState state;      ///< Time availability and relationship to the epoch.
    std::int64_t low_ns;  ///< Minimum remaining nanoseconds when available.
    std::int64_t high_ns; ///< Maximum remaining nanoseconds when available.

    /**
     * @brief Compare the lead interval with the closed reporting window.
     * @param limit Maximum permitted lead time in nanoseconds.
     * @return Yes for containment in [0, limit], no for disjointness, otherwise unknown.
     */
    Match within(std::int64_t limit) const noexcept {
        if (state == TimeState::unavailable) return unknown;
        if (high_ns < 0 || low_ns > limit) return no;
        if (low_ns >= 0 && high_ns <= limit) return yes;
        return unknown;
    }
};

/**
 * @brief Determine remaining time from the source screening epoch alone.
 * @param event Observation and timing evidence.
 * @return Signed lead interval, unavailable time, or an arithmetic overflow fault.
 */
Result<Lead> remaining_time(const ProviderEvent& event) noexcept {
    if (!event.screened_at || !event.tca) return Lead{TimeState::unavailable, 0, 0};
    const auto low = elapsed_ns(event.tca->earliest(), *event.screened_at);
    const auto high = elapsed_ns(event.tca->latest(), *event.screened_at);
    if (!low || !high) return std::unexpected(Fault::time_overflow);
    const auto state = *high < 0  ? TimeState::past
                       : *low < 0 ? TimeState::overlaps_epoch
                                  : TimeState::at_or_after_epoch;
    return Lead{state, *low, *high};
}

/**
 * @brief Check the inclusive 1,000 meter limit in the supplied representation.
 * @param miss Overall miss distance in meters, if available.
 * @return Whether the evidence establishes a miss of at most one kilometer.
 */
Match within_kilometer(const std::optional<MissMeters>& miss) noexcept {
    if (!miss) return unknown;
    const auto value = miss->evidence();
    if (auto d = std::get_if<Decimal>(&value)) return d->compare_power_of_ten(3) <= 0 ? yes : no;
    if (auto b = std::get_if<Binary64>(&value)) return b->value <= 1000 ? yes : no;
    const auto& bounds = *std::get_if<Enclosure>(&value);
    if (bounds.high <= 1000) return yes;
    if (bounds.low > 1000) return no;
    return unknown;
}

/// Represent a dimensionless probability threshold for each comparison mode.
struct Cut {
    int exponent;   ///< Base-ten exponent for exact decimal replay.
    double binary;  ///< Nearest binary64 value for binary comparator replay.
    double ceiling; ///< Smallest binary64 at or above the exact decimal threshold.
};

/// Routine probability cut. Its nearest binary64 value lies below the exact decimal.
constexpr Cut routine_cut{-7, 1e-7, 0x1.ad7f29abcaf49p-24};
/// Emergency probability cut. Its nearest binary64 value lies above the exact decimal.
constexpr Cut emergency_cut{-4, 1e-4, 0x1.a36e2eb1c432dp-14};

/**
 * @brief Test an inclusive probability threshold without changing evidence semantics.
 * @param pc Supplied collision probability, if available.
 * @param cut Threshold encodings used for the selected product.
 * @return Whether the probability reaches or exceeds the cut.
 */
Match reaches(const std::optional<Probability>& pc, Cut cut) noexcept {
    if (!pc) return unknown;
    const auto value = pc->evidence();
    if (auto d = std::get_if<Decimal>(&value))
        return d->compare_power_of_ten(cut.exponent) >= 0 ? yes : no;
    if (auto b = std::get_if<Binary64>(&value)) return b->value >= cut.binary ? yes : no;
    const auto& bounds = *std::get_if<Enclosure>(&value);
    if (bounds.low >= cut.ceiling) return yes;
    if (bounds.high < cut.ceiling) return no;
    return unknown;
}

/**
 * @brief Combine the required comparisons and retain both kinds of reason masks.
 * @param eligibility Upstream screen comparison.
 * @param time Lead time comparison.
 * @param distance Miss distance comparison, or yes when unused.
 * @param pc Probability comparison, or yes when unused.
 * @return A single reporting decision with definite failures taking precedence.
 */
Decision decide(Match eligibility, Match time, Match distance, Match pc) noexcept {
    Decision result{};
    auto require = [&](Reason reason, Match match) {
        if (match == no) result.failed = result.failed | reason;
        if (match == unknown) result.unresolved = result.unresolved | reason;
    };
    require(Reason::eligibility, eligibility);
    require(Reason::time, time);
    require(Reason::distance, distance);
    require(Reason::pc, pc);
    result.match = result.failed != Reason::none       ? no
                   : result.unresolved != Reason::none ? unknown
                                                       : yes;
    return result;
}

} // namespace

Result<ReportingResult> replay(const ProviderEvent& e, const ReportingProfile& p) noexcept {
    if (!p.supported()) return std::unexpected(Fault::unsupported_profile);
    const auto& id = e.observation;
    if (!id.primary || !id.secondary || id.primary == id.secondary || !id.message_id)
        return std::unexpected(Fault::bad_identity);
    Match eligible = unknown;
    if (e.screen) {
        if (e.screen->profile != p) return std::unexpected(Fault::profile_mismatch);
        eligible = e.screen->eligible;
        if (eligible != yes && eligible != no && eligible != unknown)
            return std::unexpected(Fault::bad_eligibility);
    }
    const auto lead = remaining_time(e);
    if (!lead) return error_of(lead);

    const auto three_days = lead->within(3 * day_ns);
    const auto near = within_kilometer(e.miss);
    const auto emergency = decide(eligible, three_days, near, reaches(e.pc, emergency_cut));

    Decision routine;
    if (p.service == Service::basic)
        routine = decide(eligible, three_days, near, reaches(e.pc, routine_cut));
    else if (p.source == Source::hac)
        routine = decide(eligible, lead->within(5 * day_ns), yes, reaches(e.pc, routine_cut));
    else
        routine = decide(eligible, lead->within(7 * day_ns), yes, yes);

    return ReportingResult{p, lead->state, routine, emergency};
}

} // namespace conjkit::reporting

namespace conjkit::reporting {
Cycle cycle(std::span<const Job> jobs, std::uint64_t snapshot, Slice start, std::span<Row> output,
            Budget budget) noexcept {
    if (!snapshot || snapshot != start.snapshot) return {start, Stop::snapshot};
    if (start.offset > jobs.size()) return {start, Stop::cursor};
    if (!budget.limit || budget.limit > max_cycle || !budget.ticks) return {start, Stop::budget};
    Cycle result{start, Stop::done, 0, 0, false};
    std::uint64_t previous = 0;
    while (result.next.offset < jobs.size()) {
        if (result.used == budget.limit) {
            result.stop = Stop::quantum;
            break;
        }
        if (result.used == output.size()) {
            result.stop = Stop::capacity;
            break;
        }
        const auto before = budget.ticks(budget.context);
        if (before < previous) {
            result.stop = Stop::clock;
            break;
        }
        if (before >= budget.deadline) {
            result.stop = Stop::deadline;
            break;
        }
        const auto& job = jobs[result.next.offset];
        const auto& observation = job.event.observation;
        auto decision = replay(job.event, job.profile);
        const bool review = !decision || observation.can_received || observation.cdm_received ||
                            observation.canceled || decision->routine.match != Match::no ||
                            decision->emergency.match != Match::no ||
                            decision->routine.unresolved != Reason::none ||
                            decision->emergency.unresolved != Reason::none;
        previous = budget.ticks(budget.context);
        if (previous < before) {
            result.stop = Stop::clock;
            break;
        }
        if (previous >= budget.deadline) {
            result.stop = Stop::deadline;
            break;
        }
        output[result.used] = {result.next.offset, observation, job.profile, decision, review};
        result.review |= review;
        result.faults += !decision;
        ++result.used;
        ++result.next.offset;
    }
    result.review |= result.stop != Stop::done;
    return result;
}
std::array<std::uint8_t, 48> wire(const Row& row) noexcept {
    std::array<std::uint8_t, 48> bytes{};
    std::size_t n = 0;
    auto put = [&](auto v) { bytes[n++] = static_cast<std::uint8_t>(v); };
    auto word = [&](std::uint64_t v, unsigned length) {
        for (auto i = length; i > 0; --i)
            put(v >> ((i - 1) * 8));
    };
    const auto& o = row.observation;
    word(row.index, 8);
    word(o.primary, 8);
    word(o.secondary, 8);
    word(o.message_id, 8);
    word(o.revision, 4);
    put(unsigned(o.cdm_received) | (unsigned(o.can_received) << 1) | (unsigned(o.canceled) << 2) |
        (unsigned(row.review) << 3));
    put(row.decision ? 0u : 1u + static_cast<unsigned>(row.decision.error()));
    put(row.requested.revision);
    put(row.requested.service);
    put(row.requested.source);
    if (row.decision) {
        put(row.decision->time);
        auto store = [&](Decision d) {
            put(d.match);
            put(d.failed);
            put(d.unresolved);
        };
        store(row.decision->routine);
        store(row.decision->emergency);
    }
    return bytes;
}
} // namespace conjkit::reporting
