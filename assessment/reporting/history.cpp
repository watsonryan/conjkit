/**
 * @file history.cpp
 * @brief Isolate receipt history before comparing revisions and local minima.
 * @author Watson
 */
#include <conjkit/history.hpp>

#include <algorithm>
#include <cmath>
#include <utility>
#include <tuple>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "conjkit history requires strict binary64 differences"
#endif

namespace conjkit::history {
namespace {
/// @brief Comparison key preserving scalar representation and interval endpoints.
using Scalar = std::tuple<unsigned, std::int64_t, int, double, double>;

/**
 * @brief Encode checked scalar evidence without decimal conversion.
 * @tparam T Validated distance or probability.
 * @param value Optional measurement in meters or dimensionless probability.
 * @return Representation tag and original numeric components.
 */
template <class T> Scalar scalar(const std::optional<T>& value) {
    if (!value) return {};
    auto x = value->evidence();
    if (auto d = std::get_if<Decimal>(&x)) return {1, d->coefficient, d->exponent, 0, 0};
    if (auto b = std::get_if<Binary64>(&x)) return {2, 0, 0, b->value, 0};
    auto a = std::get<Enclosure>(x);
    return {3, 0, 0, a.low, a.high};
}

/**
 * @brief Encode a complete reporting profile.
 * @param p Requested or observed profile.
 * @return Ordered revision, service and source.
 */
auto profile(ReportingProfile p) {
    return std::tuple{p.revision, p.service, p.source};
}

/**
 * @brief Identify a provider's message lineage across revisions.
 * @param r One receipt.
 * @return Provider namespace and message ID.
 */
auto lineage(const Receipt& r) {
    return std::pair{r.provider, r.event.observation.message_id};
}

/**
 * @brief Identify one revision within a provider message.
 * @param r One receipt.
 * @return Message lineage and revision number.
 */
auto revision(const Receipt& r) {
    return std::pair{lineage(r), r.event.observation.revision};
}

/**
 * @brief Compare evidence independently of local archive ID and receipt time.
 * @param r One receipt.
 * @return Complete typed evidence key within a message revision.
 */
auto content(const Receipt& r) {
    const auto& e = r.event;
    const auto& o = e.observation;
    auto s = e.screen.value_or(ScreenEvidence{});
    auto t = e.tca.value_or(TcaWindow::point({0}));
    return std::tuple{o.primary,      o.secondary,        o.created_at,       o.cdm_received,
                      o.can_received, o.canceled,         profile(r.profile), r.valid_until,
                      bool(e.screen), profile(s.profile), s.eligible,         e.screened_at,
                      bool(e.tca),    t.earliest(),       t.latest(),         scalar(e.miss),
                      scalar(e.pc)};
}

/**
 * @brief Compute a nonnegative duration without signed overflow across the TAI epoch.
 * @param a Earlier or later TAI label.
 * @param b Other TAI label.
 * @return Absolute difference in unsigned nanoseconds.
 */
std::uint64_t distance(Instant a, Instant b) {
    if (a < b) std::swap(a, b);
    return static_cast<std::uint64_t>(a.tai_ns) - static_cast<std::uint64_t>(b.tai_ns);
}

/**
 * @brief Compare all pairs of times in two closed brackets.
 * @param a Optional provider TCA window in TAI.
 * @param b Local TCA window in TAI.
 * @param limit Inclusive difference limit in nanoseconds.
 * @return Yes for universal agreement, no for impossible agreement, otherwise unknown.
 */
Match times(const std::optional<TcaWindow>& a, TcaWindow b, std::uint64_t limit) {
    if (!a) return Match::unknown;
    if ((a->latest() < b.earliest() && distance(a->latest(), b.earliest()) > limit) ||
        (b.latest() < a->earliest() && distance(b.latest(), a->earliest()) > limit))
        return Match::no;
    return distance(a->latest(), b.earliest()) <= limit &&
                   distance(a->earliest(), b.latest()) <= limit
               ? Match::yes
               : Match::unknown;
}

/**
 * @brief Compare a nonnegative difference against a binary64 limit without rounding a tie.
 * @param high Larger endpoint in meters.
 * @param low Smaller endpoint in meters.
 * @param limit Nonnegative difference limit in meters.
 * @return True if the exact difference exceeds the limit under nearest-even arithmetic.
 */
bool beyond(double high, double low, double limit) {
    double d = high - low;
    if (d != limit) return d > limit;
    // FastTwoSum residual for high + (-low), with high >= low >= 0.
    return high - d > low;
}

/**
 * @brief Check bounded geometry consistency without inferring precision for point data.
 * @param a Provider overall miss in meters.
 * @param b Local overall miss in meters.
 * @param limit Optional inclusive difference in meters.
 * @return Universal, impossible or uncertain agreement. Disabled checks return yes.
 */
Match misses(const std::optional<MissMeters>& a, const std::optional<MissMeters>& b,
             std::optional<double> limit) {
    if (!limit) return Match::yes;
    if (!a || !b) return Match::unknown;
    auto x = a->evidence(), y = b->evidence();
    auto l = std::get_if<Enclosure>(&x), r = std::get_if<Enclosure>(&y);
    if (!l || !r) return Match::unknown;
    if ((l->low > r->high && beyond(l->low, r->high, *limit)) ||
        (r->low > l->high && beyond(r->low, l->high, *limit)))
        return Match::no;
    if ((l->high > r->low && beyond(l->high, r->low, *limit)) ||
        (r->high > l->low && beyond(r->high, l->low, *limit)))
        return Match::unknown;
    return Match::yes;
}

/**
 * @brief Return the ordered roles for local pair lookup.
 * @param item Local minimum.
 * @return Protected and secondary IDs.
 */
auto pair_key(const Local& item) {
    return std::pair{item.key.primary, item.key.secondary};
}

/**
 * @brief Collect every compatible minimum for an ordered pair.
 * @param[in,out] row Per-receipt output with unmodified provider evidence.
 * @param local Key-sorted local inventory.
 * @param query Required TCA and optional miss agreement.
 */
void associate(Row& row, std::span<const Local> local, Query query) {
    const auto& e = row.receipt.event;
    const auto& o = e.observation;
    if (!row.receipt.provider || !o.message_id || !o.primary || !o.secondary ||
        o.primary == o.secondary) {
        row.association = Association::invalid_identity;
        return;
    }
    for (auto& item :
         std::ranges::equal_range(local, std::pair{o.primary, o.secondary}, {}, pair_key)) {
        auto t = times(e.tca, item.tca, query.time_ns);
        auto m = misses(e.miss, item.miss, query.miss_m);
        if (t != Match::no && m != Match::no) row.candidates.push_back({item.key, t, m});
    }
    if (row.candidates.empty()) return;
    const auto& first = row.candidates.front();
    if (row.candidates.size() > 1)
        row.association = Association::ambiguous;
    else
        row.association = first.time == Match::yes && first.miss == Match::yes
                              ? Association::unique
                              : Association::uncertain;
}

/**
 * @brief Group equal evidence within descending message revisions.
 * @param a First available row.
 * @param b Second available row.
 * @return True when a sorts before b in the revision traversal.
 */
bool revision_order(const Row& a, const Row& b) {
    if (revision(a.receipt) != revision(b.receipt))
        return revision(a.receipt) > revision(b.receipt);
    return content(a.receipt) < content(b.receipt);
}

/**
 * @brief Group available rows by message, revision and exact content.
 * @param[in,out] rows Receipt results receiving revision flags.
 */
void annotate(std::vector<Row>& rows) {
    std::ranges::sort(rows, revision_order);
    Instant first_higher{};
    for (std::size_t i = 0; i < rows.size();) {
        const auto& r = rows[i].receipt;
        if (!r.provider || !r.event.observation.message_id) {
            ++i;
            continue;
        }
        // Revisions are descending. A previous group in this lineage is
        // necessarily a higher revision, regardless of its receipt time.
        const bool has_higher = i > 0 && lineage(rows[i - 1].receipt) == lineage(r);
        auto end = i + 1;
        while (end < rows.size() && revision(rows[end].receipt) == revision(r))
            ++end;
        bool conflict = content(r) != content(rows[end - 1].receipt);
        auto earliest = *r.event.observation.received_at;
        for (auto j = i; j < end; ++j) {
            auto& row = rows[j];
            auto t = *row.receipt.event.observation.received_at;
            earliest = std::min(earliest, t);
            row.superseded = has_higher;
            row.late = has_higher && t > first_higher;
            row.conflict = conflict;
            row.duplicate = (j > i && content(rows[j - 1].receipt) == content(row.receipt)) ||
                            (j + 1 < end && content(rows[j + 1].receipt) == content(row.receipt));
        }
        for (auto j = i; j < end; ++j) {
            auto& row = rows[j];
            row.effective_receipt = earliest;
            row.inactive_since = row.receipt.valid_until;
            if (has_higher && (!row.inactive_since || first_higher < *row.inactive_since))
                row.inactive_since = first_higher;
        }
        first_higher = has_higher ? std::min(first_higher, earliest) : earliest;
        i = end;
    }
}

/**
 * @brief Compare receipts with deterministic tie breaking independent of input order.
 * @param a First result.
 * @param b Second result.
 * @return True when a precedes b chronologically or by the archive and evidence keys.
 */
bool chronological(const Row& a, const Row& b) {
    const auto& x = a.receipt;
    const auto& y = b.receipt;
    auto left = std::tuple{x.event.observation.received_at, revision(x), x.archive_id};
    auto right = std::tuple{y.event.observation.received_at, revision(y), y.archive_id};
    return left == right ? content(x) < content(y) : left < right;
}
} // namespace

std::expected<History, Error> replay(std::span<const Receipt> receipts,
                                     std::span<const Local> local, Query query) {
    if (query.miss_m && (!std::isfinite(*query.miss_m) || *query.miss_m < 0))
        return std::unexpected(Error::invalid_limit);
    std::vector<Local> ordered(local.begin(), local.end());
    std::ranges::sort(ordered, {}, &Local::key);
    for (std::size_t i = 0; i < ordered.size(); ++i) {
        const auto& k = ordered[i].key;
        if (!k.primary || !k.secondary || k.primary == k.secondary || !k.source || !k.snapshot)
            return std::unexpected(Error::invalid_local);
        if (i && ordered[i - 1].key == k) return std::unexpected(Error::duplicate_key);
    }
    History out{query, {}, {}};
    for (const auto& r : receipts) {
        const auto& o = r.event.observation;
        if (!o.received_at) {
            out.unknown_receipt.push_back(r.archive_id);
            continue;
        }
        if (*o.received_at > query.cutoff) continue;
        Row row{r, reporting::replay(r.event, r.profile), Association::none, {}};
        row.cutoff = query.cutoff;
        row.expired = r.valid_until && *r.valid_until <= query.cutoff;
        row.inconsistent_time = o.created_at > o.received_at || r.event.screened_at > o.received_at;
        associate(row, ordered, query);
        out.rows.push_back(std::move(row));
    }
    annotate(out.rows);
    std::ranges::sort(out.rows, chronological);
    std::ranges::sort(out.unknown_receipt);
    return out;
}
} // namespace conjkit::history
