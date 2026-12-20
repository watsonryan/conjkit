/**
 * @file history.cpp
 * @brief Receipt cutoff, revision and uncertain local association regressions.
 * @author Watson
 */
#include "reporting/fail_fast.hpp"
#include <conjkit/history.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::history;

/// @brief Signed TAI label range.
using Limits = std::numeric_limits<std::int64_t>;
/// @brief Supported test reporting profile.
constexpr auto basic = ReportingProfile::near_earth_v17(Service::basic, Source::hac);

/// @brief Construct one observation with definite routine and emergency matches.
/// @param id Archive receipt ID.
/// @param revision Message revision number.
/// @param time Local receipt in TAI nanoseconds.
/// @return Synthetic provider evidence.
Receipt receipt(std::uint64_t id, std::uint32_t revision, std::int64_t time) {
    ProviderEvent event{};
    event.observation = {1, 2, 17, revision, Instant{1}, Instant{time}, true, false, false};
    event.screen = ScreenEvidence{basic, Match::yes};
    event.screened_at = Instant{0};
    event.tca = TcaWindow::point({100});
    event.miss = *MissMeters::enclosure(10, 10);
    event.pc = *Probability::decimal(1, -4);
    return {id, 7, event, basic, {}};
}

/// @brief Create a distinct local minimum.
/// @param index Stable encounter index.
/// @param time TCA in TAI nanoseconds.
/// @return Ordered pair with exact ten-meter enclosure.
Local minimum(std::uint64_t index, std::int64_t time) {
    return {{1, 2, 3, 4, index}, TcaWindow::point({time}), *MissMeters::enclosure(10, 10)};
}

/// @brief Verify inclusive cutoff and segregation of undated and future revisions.
void cutoff() {
    auto a = receipt(1, 1, 10);
    auto later = receipt(2, 2, 11);
    later.event.observation.canceled = true;
    later.event.observation.cdm_received = false;
    later.event.observation.can_received = true;
    later.event.pc.reset();
    auto collision = receipt(3, 1, 12);
    collision.event.miss.reset();
    auto undated = receipt(4, 8, 0);
    undated.event.observation.received_at.reset();
    auto future = receipt(5, 1, 13);
    future.profile = {};
    std::array records{future, undated, collision, later, a};
    std::array local{minimum(1, 100)};
    auto before = replay(records, local, {{9}, 0});
    CHECK(before && before->rows.empty() &&
          before->unknown_receipt == std::vector<std::uint64_t>{4});
    auto at = replay(records, local, {{10}, 0});
    CHECK(at && at->rows.size() == 1);
    auto& row = at->rows.front();
    CHECK(!row.stale() && !row.duplicate && !row.conflict && !row.late);
    CHECK(row.reporting && row.reporting->emergency.match == Match::yes);
    CHECK(row.association == Association::unique);
    auto after = replay(records, local, {{11}, 0});
    CHECK(after && after->rows.size() == 2 && after->rows[0].superseded && !after->rows[0].late);
    auto& cancel = after->rows[1];
    CHECK(cancel.receipt.event.observation.canceled &&
          cancel.receipt.event.observation.can_received);
    CHECK(!cancel.receipt.event.observation.cdm_received && !cancel.stale());
    CHECK(cancel.reporting && cancel.reporting->routine.match == Match::unknown);
    CHECK(after->rows.front().reporting->routine.match == Match::yes);
    CHECK(!after->rows.front().conflict);
}

/// @brief Preserve equal arrivals, conflicts, duplicate payloads and late lower revisions.
void revisions() {
    auto a = receipt(5, 1, 10);
    auto b = receipt(4, 1, 10);
    auto conflict = receipt(3, 1, 10);
    conflict.event.pc = *Probability::binary64(1e-4);
    auto newer = receipt(2, 9, 9);
    newer.valid_until = Instant{10};
    auto separate = receipt(1, 10, 8);
    separate.provider = 8;
    std::array input{a, b, conflict, newer, separate};
    auto h = replay(input, {}, {{10}, 0});
    CHECK(h && h->rows.size() == 5);
    CHECK(!h->rows[0].stale() && !h->rows[1].superseded && h->rows[1].expired);
    CHECK(h->rows[1].stale() && !h->rows[1].late);
    for (std::size_t i = 2; i < 5; ++i) {
        auto& r = h->rows[i];
        CHECK(r.receipt.archive_id == i + 1 && r.conflict && r.late && r.stale());
        CHECK(r.duplicate == (i > 2));
    }
    std::reverse(input.begin(), input.end());
    auto reverse = replay(input, {}, {{10}, 0});
    CHECK(reverse && reverse->rows.size() == 5);
    for (std::size_t i = 0; i < 5; ++i)
        CHECK(reverse->rows[i].receipt.archive_id == h->rows[i].receipt.archive_id);
    newer.event.observation.received_at = Instant{10};
    auto same_time = replay(std::array{a, newer}, {}, {{10}, 0});
    CHECK(same_time && same_time->rows[0].superseded && !same_time->rows[0].late);
    auto repeated = replay(std::array{a, a}, {}, {{10}, 0});
    CHECK(repeated && repeated->rows.size() == 2 && repeated->rows[0].duplicate &&
          !repeated->rows[1].conflict);
}

/// @brief Exercise ordered identities, multiple minima, faults and contradictory clocks.
void identities() {
    auto r = receipt(1, 1, 10);
    auto a = minimum(1, 100), b = minimum(2, 101), c = minimum(3, 100);
    std::swap(c.key.primary, c.key.secondary);
    auto h = replay(std::array{r}, std::array{b, c, a}, {{10}, 1});
    CHECK(h && h->rows[0].association == Association::ambiguous);
    auto& links = h->rows[0].candidates;
    CHECK(links.size() == 2 && links[0].key == a.key && links[1].key == b.key);
    b.tca = a.tca;
    CHECK(replay(std::array{r}, std::array{a, b}, {{10}, 0})->rows[0].candidates.size() == 2);
    CHECK(replay(std::array{r}, std::array{c}, {{10}, 1})->rows[0].association ==
          Association::none);
    CHECK(replay({}, std::array{a, a}, {{10}, 1}).error() == Error::duplicate_key);
    c.key.secondary = c.key.primary;
    CHECK(replay({}, std::array{c}, {{10}, 1}).error() == Error::invalid_local);
    r.profile = {};
    r.event.observation.created_at = Instant{20};
    auto unsupported = replay(std::array{r}, std::array{a}, {{10}, 0});
    auto& row = unsupported->rows.front();
    CHECK(!row.reporting && row.reporting.error() == Fault::unsupported_profile);
    CHECK(row.inconsistent_time && row.association == Association::unique);
    r.profile = basic;
    r.event.observation.primary = 0;
    auto invalid = replay(std::array{r}, std::array{a}, {{10}, 0});
    CHECK(invalid->rows[0].association == Association::invalid_identity);
    CHECK(invalid->rows[0].reporting.error() == Fault::bad_identity);
}

/// @brief Replay a single pair with a fixed cutoff.
/// @param r Provider receipt.
/// @param l Local minimum.
/// @param ns Time tolerance in nanoseconds.
/// @param meters Optional distance tolerance in meters.
/// @return Result of the one comparison.
Row single(Receipt r, Local l, std::uint64_t ns, std::optional<double> meters = {}) {
    auto h = replay(std::array{r}, std::array{l}, {{10}, ns, meters});
    CHECK(h && h->rows.size() == 1);
    return h->rows.front();
}

/// @brief Verify universal, impossible and uncertain agreement at numerical boundaries.
void uncertainty() {
    auto r = receipt(1, 1, 10);
    auto a = minimum(1, 100);
    r.event.tca = *TcaWindow::between({99}, {102});
    CHECK(single(r, a, 1).association == Association::uncertain);
    CHECK(single(r, a, 2).association == Association::unique);
    r.event.tca.reset();
    CHECK(single(r, a, 0).candidates[0].time == Match::unknown);
    a.tca = TcaWindow::point({Limits::min()});
    r.event.tca = TcaWindow::point({Limits::max()});
    r.event.screened_at = Instant{Limits::min()};
    constexpr auto max = std::numeric_limits<std::uint64_t>::max();
    CHECK(single(r, a, max - 1).association == Association::none);
    auto entire = single(r, a, max);
    CHECK(entire.association == Association::unique &&
          entire.reporting.error() == Fault::time_overflow);
    r = receipt(1, 1, 10);
    a = minimum(1, 100);
    a.miss = *MissMeters::enclosure(11, 12);
    CHECK(single(r, a, 0, 2).association == Association::unique);
    CHECK(single(r, a, 0, 1).association == Association::uncertain);
    CHECK(single(r, a, 0, 0).association == Association::none);
    a.miss = *MissMeters::decimal(10, 0);
    CHECK(single(r, a, 0, 1).candidates[0].miss == Match::unknown);
    a.miss.reset();
    CHECK(single(r, a, 0, 0).association == Association::uncertain);
    CHECK(single(r, a, 0).association == Association::unique);
    double tiny = 0x1.8p-54;
    r.event.miss = *MissMeters::enclosure(1, 1);
    a.miss = *MissMeters::enclosure(tiny, tiny);
    CHECK(single(r, a, 0, std::nextafter(1., 0.)).association == Association::none);
    CHECK(replay({}, {}, {{10}, 0, -1}).error() == Error::invalid_limit);
    CHECK(replay({}, {}, {{10}, 0, std::numeric_limits<double>::quiet_NaN()}).error() ==
          Error::invalid_limit);
}
} // namespace

/// @brief Execute the provider history regression suite.
/// @return Zero after all checks pass.
int main() {
    auto original = receipt(7, 1, 90);
    original.event.observation.can_received = true;
    auto copy = original;
    copy.archive_id = 8;
    copy.event.observation.received_at = Instant{92};
    auto canceled = receipt(9, 2, 94);
    canceled.event.observation.canceled = true;
    const std::array inputs{canceled, copy, original};
    auto h = replay(inputs, {}, {{100}, 0, {}});
    CHECK(h && h->rows.size() == 3 && h->rows[0].superseded &&
          h->rows[0].receipt.event.observation.can_received);
    CHECK(h->rows[1].effective_receipt == Instant{90} && h->rows[1].inactive_since == Instant{94});
    CHECK(!h->rows[1].active_at({89}) && h->rows[1].active_at({90}) && h->rows[1].active_at({93}));
    CHECK(!h->rows[1].active_at({94}) && !h->rows[2].active_at({95}));
    auto prior = replay(inputs, {}, {{93}, 0, {}});
    CHECK(prior && prior->rows.size() == 2 && !prior->rows[1].inactive_since);
    CHECK(!prior->rows[0].active_at({94}));
    cutoff();
    revisions();
    identities();
    uncertainty();
}
