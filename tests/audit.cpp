/**
 * @file audit.cpp
 * @brief Exercise incomplete replay, ambiguous association and candidate review evidence.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/audit.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

using namespace conjkit;
using namespace conjkit::audit;

/// @brief Exercise independent lineage, nanosecond boundaries, deadlines and accounting.
void strict_replay() {
    const Cutoff view{{100}, digest::sha256("all objects including non-alerts")};
    const auto t = TcaWindow::point({200'000'000'000});
    const Trigger trigger{14, 2, {90}, Instant{85}, 3};
    Label ref{{41, 1, 2, t}, true, true, Instant{95}, trigger};
    Observation local{{91, 1, 2, t}, assessment::Priority::plan, true, false, false, Instant{90},
                      trigger};
    const std::array map{Link{41, 91}};
    Rules rule{0, 0, 0, map, 1'000'000'000};
    auto run = [&]() { return verify(view, std::array{ref}, view, std::array{local}, rule); };
    CHECK(run() && run()->complete() && run()->precision() == 1. && run()->recall() == 1.);
    for (long at : {1, 89, 90, 94, 95, 101}) {
        local.acted = Instant{at};
        auto r = run();
        if (at > 100) {
            CHECK(!r && r.error() == Error::invalid);
            continue;
        }
        CHECK(r && r->complete() == (at == 90 || at == 94));
        CHECK(r && r->late == unsigned(at < 90 || at >= 95));
        CHECK(r && r->invalid_attempts == unsigned(at < 90 || at >= 95));
    }
    local.acted = Instant{89};
    local.retries = {{Instant{94}, trigger}};
    auto retried = run();
    CHECK(retried && !retried->late && retried->invalid_attempts == 1 &&
          retried->responses.size() == 2 && !retried->complete());
    local.retries.clear();
    local.acted = Instant{94};
    ++local.trigger->id;
    CHECK(!run()->complete() && run()->lost_emergency_ids == std::vector<std::uint64_t>{41});
    local.trigger = trigger;
    --local.trigger->version;
    CHECK(!run()->complete());
    local.trigger.reset();
    CHECK(!run()->complete());
    local.trigger = trigger;
    ref.trigger->inactive_since = Instant{94};
    CHECK(!run()->complete());
    ref.trigger->inactive_since = Instant{95};
    CHECK(run()->complete());
    ref.trigger->canceled = true;
    CHECK(!run()->complete());
    ref.trigger = trigger;
    local.acted.reset();
    CHECK(run()->late == 1 && run()->pending == 0);
    ref.deadline = Instant{101};
    CHECK(run()->late == 0 && run()->pending == 1 && !run()->complete());
    ref.deadline = Instant{95};
    local.acted = Instant{94};
    local.event.time = *TcaWindow::between({101}, {86'400'000'000'000});
    auto wide = run();
    CHECK(wide && wide->links.size() == 1 && wide->matched == 0 &&
          wide->wide_ids == std::vector<std::uint64_t>{91} && !wide->complete());
    local.event.time = *TcaWindow::between({199'999'999'999}, {200'000'000'001});
    rule.width_ns = 2;
    rule.endpoint_ns = 1;
    CHECK(run()->complete());
    rule.width_ns = 1;
    CHECK(!run()->complete());
    rule.width_ns = 2;
    rule.endpoint_ns = 0;
    CHECK(!run()->complete());
    local.event.time = t;
    rule.mapping = {};
    CHECK(!run()->complete() && run()->unmapped == 1);
    rule.mapping = map;
    rule.unassessed = 1;
    CHECK(!run()->complete());
    rule.unassessed = 0;
    ref.plan = ref.emergency = false;
    ref.deadline.reset();
    ref.trigger.reset();
    local.retained_emergency = false;
    local.acted.reset();
    local.trigger.reset();
    CHECK(!run()->complete() && run()->extra_plan_ids == std::vector<std::uint64_t>{91});
    auto twin = local;
    twin.event.id = 92;
    auto split = verify(view, std::array{ref}, view, std::array{local, twin}, rule);
    CHECK(split && split->unnecessary_escalations == 2 && split->splits == 1);
    auto r2 = ref;
    r2.event.id = 42;
    auto merged = verify(view, std::array{ref, r2}, view, std::array{local}, rule);
    CHECK(merged && merged->merged == 1 && !merged->complete());
    local.priority = assessment::Priority::monitor;
    CHECK(run()->complete() && run()->workload.size() == 1);
    local.cleared = true;
    CHECK(run()->false_clearances == 1 && !run()->complete());
    std::swap(local.event.primary, local.event.secondary);
    CHECK(run()->missing_ids == std::vector<std::uint64_t>{41});
    CHECK(!verify(view, {}, view, {}, Rules{})->precision());
}

/// @brief Compare complete inventories before any probability-based selection.
/// @return Nonzero on any missed diagnosis.
int main() {
    strict_replay();
    const Cutoff view{{100}, digest::sha256("population")};
    const auto t = TcaWindow::point({200});
    const Trigger receipt{17, 1, {90}};
    const Label a{{1, 1, 2, t}, true, true, Instant{95}, receipt};
    const Observation hit{{7, 1, 2, t}, assessment::Priority::plan, true, false, false, Instant{94},
                          receipt};
    const std::array labels{a};
    const std::array hits{hit};
    auto run = compare(view, labels, view, hits, 0);
    CHECK(run && run->complete() && run->matched == 1 && run->recall() == 1);
    Observation uncertain = hit;
    uncertain.event.time = *TcaWindow::between({101}, {86'400'000'000'000LL});
    run = compare(view, labels, view, std::array{uncertain}, 0);
    CHECK(run && !run->complete() && run->matched == 0 && run->links.size() == 1);
    uncertain = hit;
    uncertain.acted = Instant{1};
    CHECK(!compare(view, labels, view, std::array{uncertain}, 0)->complete());
    uncertain = hit;
    uncertain.trigger->version = 2;
    run = compare(view, labels, view, std::array{uncertain}, 0);
    CHECK(run && run->unverified_responses == 1 && run->late == 1);
    uncertain.trigger.reset();
    CHECK(!compare(view, labels, view, std::array{uncertain}, 0)->complete());
    uncertain = hit;
    uncertain.acted = receipt.received;
    CHECK(compare(view, labels, view, std::array{uncertain}, 0)->complete());
    uncertain.event.time = *TcaWindow::between({199}, {201});
    CHECK(!compare(view, labels, view, std::array{uncertain}, 0)->complete());
    CHECK(compare(view, labels, view, std::array{uncertain}, 0, 1)->complete());
    auto optional = a;
    optional.emergency = false;
    optional.plan = false;
    optional.deadline.reset();
    CHECK(!compare(view, std::array{optional}, view, hits, 0)->complete());
    auto later = view;
    ++later.at.tai_ns;
    CHECK(!compare(view, labels, later, hits, 1));
    later = view;
    later.population = digest::sha256("different");
    CHECK(!compare(view, labels, later, hits, 1));
    CHECK(!compare(view, labels, view, std::array{hit, hit}, 1));
    auto other = hit;
    other.event.id = 8;
    other.event.time = TcaWindow::point({201});
    other.acted = Instant{95};
    run = compare(view, labels, view, std::array{other, hit}, 0);
    CHECK(run && run->extra == 1 && run->matched == 1 && !run->complete());
    run = compare(view, labels, view, std::array{other, hit}, 1);
    CHECK(run && !run->complete() && run->splits == 1 && run->matched == 0);
    CHECK(run && run->links[0].candidate == 7 && run->links[1].candidate == 8);
    auto b = a;
    b.event.id = 2;
    run = compare(view, std::array{a, b}, view, hits, 0);
    CHECK(run && run->merged == 1 && !run->complete() && run->recall() == 0);
    other.event.primary = 2;
    other.event.secondary = 1;
    run = compare(view, labels, view, std::array{other}, 1);
    CHECK(run && run->missed == 1 && run->extra == 1 && run->lost_emergency == 1 && run->late == 1);
    other = hit;
    other.acted = Instant{95};
    other.retained_emergency = false;
    other.unresolved = true;
    other.cleared = true;
    other.priority = assessment::Priority::monitor;
    run = compare(view, labels, view, std::array{other}, 1);
    CHECK(run && !run->complete() && run->late == 1 && run->unresolved == 1 &&
          run->lost_emergency == 1);
    CHECK(run && run->false_clearances == 1 && run->missed_escalations == 1);
    other.acted = Instant{101};
    CHECK(!compare(view, labels, view, std::array{other}, 0));
    other = hit;
    other.event.time = TcaWindow::point({std::numeric_limits<std::int64_t>::max()});
    b.event.time = TcaWindow::point({std::numeric_limits<std::int64_t>::min()});
    CHECK(compare(view, std::array{b}, view, std::array{other}, 0)->missed == 1);
    CHECK(compare(view, std::array{b}, view, std::array{other}, UINT64_MAX)->matched == 1);
    CHECK(!compare(view, {}, view, {}, 0)->recall());
    const auto id = digest::sha256("nominal plus full variant inventory");
    evidence::Scope scope{id,    1,
                          2,     {101},
                          {105}, sequence::Code::independent_enclosure,
                          id,    evidence::Predicate::overlap};
    scope.support = sequence::Support::interval;
    scope.origin = Instant{101};
    scope.identity = {1, 2, 11, 12, 1., sequence::Provider::ephemeris, id, id, id, id, id, id};
    std::array scopes{scope, scope};
    scopes[1].scenario = 3;
    const Review policy{id, {100}, 1e-6, true, true, true, true, scopes};
    const std::array<std::uint64_t, 2> required{2, 3};
    Variant first{2, id, {101}, true, true, true, true, 1e-6};
    first.support = evidence::Record{scope,
                                     {99},
                                     {101},
                                     id,
                                     evidence::Source::independent,
                                     evidence::Status::applicable,
                                     Enclosure{0., 1e-6}};
    auto second = first;
    second.id = 3;
    second.support->scope = scopes[1];
    CHECK(review(policy, required, std::array{second, first})->ready_for_review());
    auto unsupported = first;
    unsupported.post_pc_upper = 0.;
    unsupported.support.reset();
    auto scalar = review(policy, required, std::array{second, unsupported});
    CHECK(scalar && scalar->unresolved == 1 && !scalar->ready_for_review());
    auto absent = policy;
    absent.scopes = absent.scopes.first(1);
    auto unbound = review(absent, required, std::array{second, first});
    CHECK(unbound && unbound->unresolved == 1 && !unbound->ready_for_review());
    CHECK(!review(policy, required, std::array{first, first}));
    CHECK(!review(policy, required, std::array{first})->ready_for_review());
    second.no_adverse_secondary = false;
    second.robust_geometry = false;
    second.post_pc_upper = std::nextafter(1e-6, 1.);
    second.complete = false;
    second.valid_until = policy.now;
    second.run = {};
    second.reconstructed = false;
    auto result = review(policy, required, std::array{first, second});
    CHECK(result && result->missing == 0 && result->stale == 1 && result->unresolved == 1 &&
          result->new_risk == 1);
    CHECK(result && result->geometry == 1 && result->invalidated == 1 && result->excess_risk == 1 &&
          result->unreconciled == 1);
    auto pending = policy;
    pending.coordinated = false;
    pending.scopes = pending.scopes.first(1);
    CHECK(!review(pending, std::array<std::uint64_t, 1>{2}, std::array{first})->ready_for_review());
    second.post_pc_upper = std::numeric_limits<double>::quiet_NaN();
    CHECK(!review(policy, required, std::array{first, second}));
    return finish();
}
