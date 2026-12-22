/**
 * @file orbital_rescreen.cpp
 * @brief Exercise multi-visit associations, replacement roles, manifest changes and authority.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include <conjkit/orbital_rescreen.hpp>
#include "orbital_controls.hpp"
#include <cfenv>

namespace {
using namespace orbital_test;
using namespace conjkit::rescreen;
using orbital_fleet::Plan;

/// @brief Per-slab numerical control.
constexpr screen::RefinementOptions options{1e-4, 40, 8191};
/// @brief Small sphere for exact polynomial visits.
const schedule::Sweep small{screen::Sphere{.125}, screen::Sphere{.125}};
/// @brief Single-slab test profile.
const std::array single_shape{std::optional{small}};
/// @brief Required secondary object.
constexpr std::array<std::uint64_t, 1> others{20};

/// @brief Build one synthetic complete receipt inventory.
/// @return Run with all families available over the complete fixture.
manifest::Run inputs() {
    manifest::Run result{at(0s), at(300s), {}};
    for (unsigned k = 1; k <= static_cast<unsigned>(manifest::Kind::policy); ++k)
        result.inputs.push_back({static_cast<manifest::Kind>(k), k, 0, at(0s), at(0s), at(240s),
                                 digest::sha256(std::to_string(k))});
    return result;
}

/// @brief Analyze one required candidate against a full nominal pair inventory.
/// @param plan Nominal ledger and aligned profile.
/// @param change Replacement ledger with the same secondary products.
/// @return Entire bounded replacement study.
Campaign compare(const Plan& plan, const trajectory::Ledger& change) {
    const std::array requested{RequiredTrajectory{1, Role::candidate, {}, change.identity()}};
    const std::array supplied{Replacement{1, change}};
    return bounded(plan, {plan.ledger.identity(), others, requested}, supplied, inputs()).value();
}

/// @brief Count individual visit changes in the complete output.
/// @param changes List of independent per-visit conclusions.
/// @param kind Target outcome.
/// @return Number of changes with the requested outcome.
std::size_t count(const std::vector<VisitDelta>& changes, VisitChange kind) {
    return static_cast<std::size_t>(std::ranges::count(changes, kind, &VisitDelta::change));
}

/// @brief Generate a complete six-second primary trajectory with two independently known minima.
/// @param second Time of the second zero.
/// @param shift Additive shift in both zero times.
/// @return Normalized pair ledger.
trajectory::Ledger two(double second, double shift = 0.) {
    const auto a = polynomial("A", [=](double t) {
        const double x = t - shift;
        return io::State{{(x - 1.) * (x - second), 0., 0.}, {2. * x - 1. - second, 0., 0.}};
    });
    return pair(a, polynomial("B", zero));
}

/// @brief Test repeated, shifted, introduced and removed visits within one pair-slab.
void visits() {
    const auto nominal = two(5.);
    const Plan plan{nominal, single_shape, volume_id, options, 10};
    auto result = compare(plan, two(3.));
    CHECK(result.complete() && result.nominal.coverage.hits == 1);
    const auto& variant = result.scenarios.at(0);
    CHECK(variant.study.coverage.hits == 1 && variant.study.pairs.at(0).detail.visits.size() == 2);
    CHECK(count(variant.changes, VisitChange::introduced) == 1);
    CHECK(count(variant.changes, VisitChange::removed) == 1);
    CHECK(count(variant.changes, VisitChange::shifted) == 1);
    for (const auto& delta : variant.changes) {
        CHECK(delta.primary == 10 && delta.secondary == 20);
        if (delta.nominal) CHECK(delta.nominal->snapshot == result.nominal.snapshot);
        if (delta.replacement) CHECK(delta.replacement->snapshot == variant.study.snapshot);
    }
    result = compare(plan, two(5.));
    CHECK(result.complete() && count(result.scenarios.at(0).changes, VisitChange::repeated) == 2);
    result = compare(plan, two(5., .01));
    CHECK(result.complete() && count(result.scenarios.at(0).changes, VisitChange::shifted) == 2);
    const auto both = pair(polynomial("A", zero), polynomial("B", zero));
    result = compare(plan, both);
    CHECK(!result.complete() && count(result.scenarios.at(0).changes, VisitChange::ambiguous) == 3);
    for (const auto& delta : result.scenarios.front().changes)
        CHECK(delta.topology == VisitTopology::merged &&
              bool(delta.nominal) != bool(delta.replacement));
    result = compare({both, single_shape, volume_id, options, 10}, nominal);
    CHECK(!result.complete() &&
          count(result.scenarios.front().changes, VisitChange::ambiguous) == 3);
    for (const auto& delta : result.scenarios.front().changes)
        CHECK(delta.topology == VisitTopology::split &&
              bool(delta.nominal) != bool(delta.replacement));
    const auto unbounded = pair(polynomial("A", zero), polynomial("B", zero), {});
    result = compare({unbounded, single_shape, volume_id, options, 10}, nominal);
    CHECK(!result.complete() && count(result.scenarios.at(0).changes, VisitChange::uncovered) == 2);
    CHECK(!count(result.scenarios.at(0).changes, VisitChange::introduced));
    result = compare(plan, unbounded);
    CHECK(!result.complete() && count(result.scenarios.at(0).changes, VisitChange::uncovered) == 2);
}

/// @brief Outer brackets can overlap when two real visits provably do not.
void contact_support() {
    const auto crossing = [](double center) {
        return pair(
            polynomial("A",
                       [=](double t) { return io::State{{t - center, 0., 0.}, {1., 0., 0.}}; }),
            polynomial("B", zero));
    };
    const auto nominal = crossing(2.);
    const Plan plan{nominal, single_shape, volume_id, options, 10};
    // Unit speed at radius 1/8 gives two closed intervals of length exactly 1/4 s.
    // The true gap is 1 microsecond, while the screen stops after 100 microseconds.
    const auto close = compare(plan, crossing(2.25 + 1.e-6));
    const auto& changes = close.scenarios.front().changes;
    CHECK(changes.size() == 1 && changes[0].nominal && changes[0].replacement &&
          changes[0].nominal->confirmed && changes[0].replacement->confirmed);
    CHECK(!close.complete() && count(changes, VisitChange::ambiguous) == 1);
    const auto overlap = compare(plan, crossing(2.24));
    CHECK(overlap.complete() &&
          count(overlap.scenarios.front().changes, VisitChange::shifted) == 1);
    const auto separate = compare(plan, crossing(2.26));
    CHECK(separate.complete() &&
          count(separate.scenarios.front().changes, VisitChange::removed) == 1 &&
          count(separate.scenarios.front().changes, VisitChange::introduced) == 1);
}

/// @brief An unresolved gap between two inside cells can hide two distinct contacts.
void hidden_gap() {
    const auto always = pair(polynomial("A", zero), polynomial("B", zero));
    // The endpoints are inside, but the center is 2^-40 m outside. The complete
    // excursion beyond the radius lasts 2^-16 s, below the 100 microsecond stop.
    const auto excursion = polynomial("A", [](double t) {
        const double d = t - 3.;
        return io::State{{.125 + 0x1p-40 - d * d / 64., 0., 0.}, {-d / 32., 0., 0.}};
    });
    const auto candidate = pair(excursion, polynomial("B", zero));
    const auto result = compare({always, single_shape, volume_id, options, 10}, candidate);
    const auto& scenario = result.scenarios.front();
    const auto& detail = scenario.study.pairs.front().detail;
    CHECK(detail.visits.size() == 1 && detail.visits.front().confirmed);
    CHECK(detail.uncertain_contact && !detail.limited);
    CHECK(!result.complete() && count(scenario.changes, VisitChange::ambiguous) == 1);
}

/// @brief A confirmed endpoint cannot excuse unlocalized uncertainty across a whole slab.
void exhausted() {
    const auto origin_body = polynomial("A", zero);
    const auto passing =
        polynomial("B", [](double t) { return io::State{{t, 0., 0.}, {1., 0., 0.}}; });
    const auto ledger = pair(origin_body, passing);
    const auto study = compare({ledger, single_shape, volume_id, {1e-12, 0, 1}, 10}, ledger);
    const auto& schedule = study.nominal.pairs.at(0).detail;
    CHECK(schedule.limited && schedule.uncertain_contact);
    CHECK(!study.complete());
    CHECK(count(study.scenarios.front().changes, VisitChange::ambiguous) == 1);
    const Plan request{ledger, single_shape, volume_id, {1e-12, 0, 1}, 10};
    const auto jobs = shards::Inventory::freeze(request, study.manifest, 1).value();
    const std::array packets{jobs.execute(*jobs.task(0)).value()};
    const auto report = jobs.join(packets);
    CHECK(report.reconciled() && report.classified() && !report.qualified());
}

/// @brief Preserve both incident contact limits at a maneuver edge.
void impulse() {
    auto first = [](double t) { return io::State{{t - 3., 0, 0}, {1., 0, 0}}; };
    auto last = [](double t) { return io::State{{3. - t, 0, 0}, {-1., 0, 0}}; };
    const std::array times{at(3s)};
    const auto craft = product("A", {block(0, 3, 3, first), block(3, 6, 3, last)});
    const auto ledger = pair(craft, polynomial("B", zero), exact, times);
    const std::array shapes{std::optional{small}, std::optional{small}};
    const auto result = compare({ledger, shapes, volume_id, options, 10}, ledger);
    CHECK(result.complete());
    const auto& change = result.scenarios.at(0);
    const auto& edge = change.study.pairs.at(0).detail.boundaries.at(1);
    CHECK(edge.impulse && edge.before == screen::Occupancy::inside &&
          edge.after == screen::Occupancy::inside);
    CHECK(count(change.changes, VisitChange::repeated) == 2);
    CHECK(change.changes.at(0).nominal->end_cell == change.changes.at(1).nominal->first_cell);
}

/// @brief Bind all required roles and check manifest applicability, late revisions and expiration.
void revision() {
    const auto original = two(5.), a = two(3.), b = two(4.), actual = two(3., .01);
    const Plan plan{original, single_shape, volume_id, options, 10};
    const std::array requests{RequiredTrajectory{8, Role::dispersion, 7, b.identity()},
                              RequiredTrajectory{7, Role::candidate, {}, a.identity()},
                              RequiredTrajectory{9, Role::reconstruction, 7, actual.identity()}};
    const Requirements required{original.identity(), others, requests};
    const std::array variants{Replacement{9, actual}, Replacement{7, a}, Replacement{8, b}};
    const auto run = inputs();
    const auto result = bounded(plan, required, variants, run).value();
    CHECK(result.complete() && result.scenarios.size() == 3 && result.scenarios.at(0).id == 7);
    CHECK(count(result.scenarios.at(2).against_candidate, VisitChange::shifted) == 2);
    const std::array reordered{variants[2], variants[0], variants[1]};
    const auto replay = bounded(plan, required, reordered, run).value();
    CHECK(replay.complete() && replay.identity == result.identity);
    const std::array reordered_duties{requests[1], requests[2], requests[0]};
    const auto workers =
        bounded(plan, {original.identity(), others, reordered_duties}, reordered, run, 1).value();
    CHECK(workers.complete() && workers.identity == result.identity);
    // Directed rounding stops the scheduler. Local workers report that fault as a direct
    // screen does, and not a failure of the workers.
    const auto rounding = std::fegetround();
    if (std::fesetround(FE_DOWNWARD) == 0) {
        const auto direct = bounded(plan, required, variants, run);
        const auto shared = bounded(plan, required, variants, run, 1);
        CHECK(std::fesetround(rounding) == 0);
        CHECK(!direct &&
              direct.error() == BoundedFailure{schedule::Error::unsupported_environment});
        CHECK(!shared && shared.error() == direct.error());
    }
    auto corrupted = workers;
    corrupted.scenarios.erase(corrupted.scenarios.begin() + 1);
    CHECK(!corrupted.complete() && !current(corrupted, run, run, at(1s)));
    auto wrong_parent = requests;
    wrong_parent[0].parent_id = 9;
    CHECK(!bounded(plan, {original.identity(), others, wrong_parent}, variants, run));
    CHECK(!bounded(plan, required, std::span{variants}.first(2), run));
    const std::array duplicated{variants[0], variants[1], variants[1]};
    CHECK(!bounded(plan, required, duplicated, run));
    const std::array stale{Replacement{9, b}, variants[1], variants[2]};
    CHECK(!bounded(plan, required, stale, run));
    auto wrong = required;
    wrong.nominal[0] ^= 1;
    CHECK(!bounded(plan, wrong, variants, run));
    const std::array<std::uint64_t, 2> larger{20, 30};
    wrong = required;
    wrong.secondaries = larger;
    CHECK(!bounded(plan, wrong, variants, run));
    CHECK(current(result, run, run, at(1s)) == manifest::Change::current);
    CHECK(current(result, run, run, at(300s)) == manifest::Change::expired);
    for (auto kind :
         {manifest::Kind::catalog, manifest::Kind::ephemeris, manifest::Kind::maneuvers,
          manifest::Kind::methods, manifest::Kind::screening, manifest::Kind::covariance}) {
        auto later = run;
        later.cutoff = at(2s);
        auto& input = *std::ranges::find(later.inputs, kind, &manifest::Input::kind);
        input.received = at(1s);
        input.hash[0] ^= 1;
        CHECK(current(result, run, later, at(2s)) == manifest::Change::dependencies);
        CHECK(!current(result, later, later, at(2s)));
        input.through = at(5s);
        CHECK(current(result, run, later, at(2s)) == manifest::Change::missing_coverage);
    }
}

/// @brief Shift epochs and translations, resample, and force a late correction at the same keys.
void late_revisions() {
    const std::array<std::uint64_t, 2> required_ids{30, 20};
    for (const bool translated : {false, true})
        for (const int step : {6, 3}) {
            const int epoch = translated ? 90 : 0;
            const double offset = translated ? 7'000'000. : 0.;
            auto make = [&](double velocity, std::uint64_t revision) {
                auto line = [&](std::string name, double initial, double rate) {
                    return product(std::move(name), {block(epoch, epoch + 6, step, [=](double t) {
                                       return io::State{
                                           {offset + initial + rate * (t - epoch), 0., 0.},
                                           {rate, 0., 0.}};
                                   })});
                };
                const auto craft = line("A", 0., velocity), old = line("B", 10., 0.),
                           other = line("C", 2., 0.);
                const std::array sources{
                    trajectory::Source{craft, 10, revision, {}, exact, bounds_id},
                    trajectory::Source{old, 20, 1, {}, exact, bounds_id},
                    trajectory::Source{other, 30, 1, {}, exact, bounds_id}};
                return trajectory::normalize(
                           sources, table,
                           {at(seconds{epoch}), at(seconds{epoch + 6}), io::Frame::gcrf, 6s})
                    .value();
            };
            const auto ledger = make(0., 1), candidate = make(1., 1), corrected = make(1., 2);
            const std::vector<std::optional<schedule::Sweep>> shapes(6 / step, small);
            const Plan plan{ledger, shapes, volume_id, options, 10};
            const std::array duties{
                RequiredTrajectory{101, Role::candidate, {}, candidate.identity()}};
            const std::array proposed{Replacement{101, candidate}};
            const Requirements required{ledger.identity(), required_ids, duties};
            const auto run = inputs();
            const auto direct = bounded(plan, required, proposed, run).value();
            const auto via_jobs = bounded(plan, required, proposed, run, 1).value();
            CHECK(direct.complete() && via_jobs.complete() && direct.identity == via_jobs.identity);
            CHECK(direct.nominal.coverage.hits == 0);
            const auto& delta = direct.scenarios.at(0).changes;
            CHECK(delta.size() == 1 && delta.at(0).secondary == 30 &&
                  delta.at(0).change == VisitChange::introduced);
            const auto& detail = direct.scenarios.at(0).study.pairs.at(1).detail;
            const auto& visit = detail.visits.at(0);
            CHECK(visit.confirmed &&
                  detail.cells.at(visit.first_cell).begin_fraction * step <= 2. &&
                  detail.cells.at(visit.end_cell - 1).end_fraction * step >= 2.);
            CHECK(corrected.identity() != candidate.identity());
            const std::array update{Replacement{101, corrected}};
            CHECK(!bounded(plan, required, update, run));
            const std::array new_duties{
                RequiredTrajectory{101, Role::candidate, {}, corrected.identity()}};
            const auto rerun =
                bounded(plan, {ledger.identity(), required_ids, new_duties}, update, run, 2)
                    .value();
            CHECK(rerun.complete() && rerun.identity != direct.identity);
            const Plan model{candidate, shapes, volume_id, options, 10};
            const auto workers = shards::Inventory::freeze(model, direct.manifest, 1).value();
            std::vector<shards::BoundedPacket> packets{workers.execute(*workers.task(0)).value()};
            const auto lost = workers.join(packets);
            CHECK(!lost.qualified() &&
                  !shards::matches(lost, direct.manifest, direct.scenarios.at(0).study));
            packets.push_back(workers.execute(*workers.task(1)).value());
            std::ranges::reverse(packets);
            const auto recovered = workers.join(packets);
            CHECK(shards::matches(recovered, direct.manifest, direct.scenarios.at(0).study));
            CHECK(!shards::matches(recovered, direct.manifest, rerun.scenarios.at(0).study));
        }
}

/// @brief Test exact source matching across a full orbital re-screen and changed role inventory.
void orbital() {
    const auto ledger = orbit();
    const schedule::Sweep sphere{screen::Sphere{1000}, screen::Sphere{1000}};
    const std::array shapes{std::optional{sphere}, std::optional{sphere}};
    const Plan plan{ledger, shapes, volume_id, options, 10};
    const std::array<std::uint64_t, 2> all{30, 20};
    const std::array requests{RequiredTrajectory{1, Role::candidate, {}, ledger.identity()}};
    const std::array variants{Replacement{1, ledger}};
    const auto result =
        bounded(plan, {ledger.identity(), all, requests}, variants, inputs()).value();
    const auto& candidate = result.scenarios.at(0);
    CHECK(result.complete() && candidate.study.coverage.outside == 3 &&
          candidate.study.coverage.hits == 1);
    CHECK(count(candidate.changes, VisitChange::repeated) == 1);
    const auto& detail = candidate.study.pairs.at(0).detail;
    const auto& visit = detail.visits.at(0);
    CHECK(visit.confirmed && detail.cells.at(visit.first_cell).begin_fraction * 120. <= 119.9);
    CHECK(detail.cells.at(visit.end_cell - 1).end_fraction * 120. >= 119.9);
    CHECK(!bounded(plan, {ledger.identity(), others, requests}, variants, inputs()));
    const auto updated = orbit(120, 120.);
    const std::array newer{RequiredTrajectory{1, Role::candidate, {}, updated.identity()}};
    const std::array revised{Replacement{1, updated}};
    CHECK(!bounded(plan, {ledger.identity(), all, newer}, revised, inputs()));
}
/// @brief A gap outside a nominal visit still prevents claiming full replacement coverage.
void uncovered_removal() {
    const auto b = product("B", {block(0, 6, 3, zero)});
    const auto a =
        polynomial("A", [](double t) { return io::State{{t - 5., 0., 0.}, {1., 0., 0.}}; });
    const auto late =
        product("A", {block(3, 6, 3, [](double) { return io::State{{20., 0., 0.}, {}}; })});
    const auto nominal = pair(a, b), candidate = pair(late, b);
    const std::array shapes{std::optional{small}, std::optional{small}};
    auto result = compare({nominal, shapes, volume_id, options, 10}, candidate);
    CHECK(!result.complete() && result.scenarios[0].study.coverage.missing == 1);
    CHECK(result.scenarios[0].changes.size() == 1 &&
          result.scenarios[0].changes[0].change == VisitChange::uncovered);
    const auto supported = product(
        "A", {block(3, 6, 3, [](double t) { return io::State{{t - 5., 0., 0.}, {1., 0., 0.}}; })});
    const auto local = compare({nominal, shapes, volume_id, options, 10}, pair(supported, b));
    CHECK(!local.complete() && local.scenarios[0].study.coverage.missing == 1);
    const auto& changes = local.scenarios[0].changes;
    CHECK(changes.size() == 1 && (changes[0].change == VisitChange::repeated ||
                                  changes[0].change == VisitChange::shifted));
    result = compare({candidate, shapes, volume_id, options, 10}, nominal);
    CHECK(!result.complete() && !count(result.scenarios[0].changes, VisitChange::introduced));
}

/// @brief Pair identity survives opposite source ordering and retains physical impulse sides.
void reversed_comparisons() {
    const auto a =
        polynomial("A", [](double t) { return io::State{{t - 3., 0., 0.}, {1., 0., 0.}}; });
    const auto b = polynomial("B", zero);
    const auto c = polynomial("C", [](double) { return io::State{{2., 0., 0.}, {}}; });
    const std::array sources{trajectory::Source{a, 10, 1, {}, exact, bounds_id},
                             trajectory::Source{b, 20, 1, {}, exact, bounds_id},
                             trajectory::Source{c, 30, 1, {}, exact, bounds_id}};
    const std::array reverse{sources[2], sources[1], sources[0]};
    const trajectory::Request request{at(0s), at(6s), io::Frame::gcrf, 6s};
    const auto nominal = trajectory::normalize(sources, table, request).value();
    const auto alternative = trajectory::normalize(reverse, table, request).value();
    const std::array requested{RequiredTrajectory{1, Role::candidate, {}, alternative.identity()}};
    const std::array supplied{Replacement{1, alternative}};
    const std::array<std::uint64_t, 2> secondaries{30, 20};
    auto result = bounded({nominal, single_shape, volume_id, options, 10},
                          {nominal.identity(), secondaries, requested}, supplied, inputs())
                      .value();
    auto& changes = result.scenarios.at(0).changes;
    CHECK(result.complete() && count(changes, VisitChange::repeated) == 2);
    for (const auto& delta : changes) {
        CHECK(delta.nominal && delta.replacement && delta.nominal->pair != delta.replacement->pair);
        CHECK(result.nominal.pairs.at(delta.nominal->pair).secondary == delta.secondary);
        CHECK(result.scenarios[0].study.pairs.at(delta.replacement->pair).secondary ==
              delta.secondary);
    }
    changes.front().topology = VisitTopology::split;
    CHECK(!result.complete());
}

/// @brief Relabeling a four-meter jump as a new orbit estimate cannot prove removal.
void reset() {
    const auto path = [](double t) { return io::State{{t - 5., 0., 0.}, {1., 0., 0.}}; };
    const auto b = product("B", {block(0, 6, 3, zero)});
    const auto a = product("A", {block(0, 3, 3, path), block(3, 6, 3, [](double t) {
                                     return io::State{{t - 1., 0., 0.}, {1., 0., 0.}};
                                 })});
    const auto nominal = pair(polynomial("A", path), b);
    const std::array edges{
        trajectory::Boundary{at(3s), trajectory::BoundaryKind::estimate_reset, io::Frame::gcrf}};
    const std::array sources{trajectory::Source{a, 10, 2, {}, exact, bounds_id, {}, edges},
                             trajectory::Source{b, 20, 1, {}, exact, bounds_id}};
    const auto variant = trajectory::normalize(sources, table, nominal.request());
    CHECK(variant.has_value());
    if (!variant) return;
    const std::array shapes{std::optional{small}, std::optional{small}};
    const auto result = compare({nominal, shapes, volume_id, options, 10}, *variant);
    CHECK(!result.complete());
    CHECK(count(result.scenarios.at(0).changes, VisitChange::removed) == 0);
    CHECK(count(result.scenarios.at(0).changes, VisitChange::uncovered) == 1);
}
} // namespace

/// @brief Exercise multi-visit tracking, burns, scenarios and manifest validity.
/// @return Zero on successful verification.
int main() {
    subcase("f4.ambiguous", [] {
        reset();
        uncovered_removal();
        reversed_comparisons();
        visits();
        contact_support();
        hidden_gap();
        exhausted();
    });
    subcase("f4.split", impulse);
    subcase("f4.revisions", [] {
        revision();
        orbital();
        late_revisions();
    });
    return finish();
}
