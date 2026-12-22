/**
 * @file tiles.cpp
 * @brief Compare bounded streamed geometry with the exhaustive full-history oracle.
 * @author Watson
 */
#include <conjkit/tiles.hpp>
#include <conjkit/ephemeris_pc.hpp>
#include "orbital_controls.hpp"
#include <algorithm>
#include <bit>
#include <cfenv>
#include <chrono>
#include <iostream>
#include <map>
#include <numbers>
#include <random>
#include <set>
#include <tuple>

namespace {
using namespace orbital_test;
using namespace conjkit::tiles;
/// @brief Strict comparison policy.
constexpr screen::RefinementOptions options{1.e-4, 40, 8191};
/// @brief A unit radius fixed sphere.
const schedule::Sweep unit{screen::Sphere{1.}, screen::Sphere{1.}};

/// @brief Independent pointwise oracle over the original normalized products.
void exact_cases() {
    const auto a = polynomial("A", zero);
    const auto b = polynomial("B", [](double t) {
        return io::State{{(t - 1.) * (t - 5.), 0., 0.}, {2. * t - 6., 0., 0.}};
    });
    const std::array sources{trajectory::Source{a, 1, 1, {}, exact, bounds_id},
                             trajectory::Source{b, 2, 1, {}, exact, bounds_id}};
    trajectory::Request request{at(0s), at(6s), io::Frame::gcrf, 6s};
    request.splits = {at(1s), at(3s), at(5s)};
    const auto reference = trajectory::normalize(sources, table, request).value();
    const std::vector<std::optional<schedule::Sweep>> shapes(4, unit);
    const auto audit = orbital_fleet::scan({reference, shapes, volume_id, options},
                                           orbital_fleet::Mode::exhaustive)
                           .value();
    request.splits.clear();
    const auto tasks =
        prepare({sources, table, request, reference.edges(), shapes, volume_id, options, 1})
            .value();
    auto study = tasks.scan().value();
    CHECK(study.coverage.total == audit.coverage.total);
    CHECK(study.coverage.hits == audit.coverage.hits);
    CHECK(study.visits.size() == 2);
}

/// @brief Screen native inputs and a mixed roster. A replacement removes one crossing.
void native_tiles() {
    namespace tr = trajectory;
    tr::NativeProduct a, b;
    a.object_id = "A";
    b.object_id = "B";
    auto& primary = a.segments.emplace_back();
    auto& moving = b.segments.emplace_back();
    primary.frame = moving.frame = tr::Frame::gcrf;
    primary.samples = {{at(0s), {}}, {at(6s), {}}};
    moving.samples = {{at(0s), {{-3., 0., 0.}, {1., 0., 0.}}},
                      {at(6s), {{3., 0., 0.}, {1., 0., 0.}}}};
    const std::array native{tr::NativeSource{a, 1, 1, {}, exact, bounds_id},
                            tr::NativeSource{b, 2, 1, {}, exact, bounds_id}};
    const std::array edges{at(0s), at(3s), at(6s)};
    const std::array<std::optional<schedule::Sweep>, 2> shapes{unit, unit};
    const tr::Request request{at(0s), at(6s), tr::Frame::gcrf, 6s};
    Plan plan{{}, {}, request, edges, shapes, volume_id, options, 1};
    plan.native = native;
    const auto count = [](const auto& jobs, std::size_t expected) {
        if (!jobs) return false;
        const auto study = jobs->scan();
        return study && study->visits.size() == expected;
    };
    CHECK(count(prepare(plan), 1));
    auto fixed = polynomial("A", zero);
    const std::array first{tr::Source{fixed, 1, 1, {}, exact, bounds_id}};
    plan.sources = first;
    plan.native = plan.native.last(1);
    CHECK(!prepare(plan));
    plan.offsets = table;
    auto combined = prepare(plan);
    CHECK(count(combined, 1));
    if (!combined) return;
    auto alternate = b;
    for (auto& sample : alternate.segments.front().samples)
        sample.state.position_m[1] = 5.;
    const std::array replacement{tr::NativeSource{alternate, 2, 2, {}, exact, bounds_id}};
    auto changed = combined->overlay({}, replacement);
    CHECK(count(changed, 0) && !changed->overlay({}, replacement));
    plan.native = native;
    CHECK(!prepare(plan));
}

/// @brief Compare sparse evidence with every closed pair-slab and each retained visit.
/// @param ledger Full-history reference including original covariance support.
/// @param reference Exhaustive pair result.
/// @param indexed Nonstreaming indexed traversal.
/// @param study Reconciled tiled output.
void compare(const trajectory::Ledger& ledger, const orbital_fleet::Study& reference,
             const orbital_fleet::Study& indexed, const Study& study) {
    const auto& r = reference.coverage;
    const auto& t = study.coverage;
    CHECK(r.total == t.total && r.hits == t.hits && r.outside == t.outside &&
          r.unresolved == t.unresolved && r.missing == t.missing && r.faults == t.faults);
    CHECK(t.total == t.pruned + t.tested && t.tested == study.records.size());
    std::size_t jobs = 0, rows = 0, visits = 0, events = 0;
    for (const auto& proof : study.proofs) {
        CHECK(proof.first == jobs && proof.end > proof.first &&
              proof.hulls.size() == ledger.tracks().size());
        jobs = proof.end;
    }
    CHECK(jobs + 1 == ledger.edges().size());
    CHECK(reference.pairs.size() == indexed.pairs.size());
    for (std::size_t i = 0; i < reference.pairs.size(); ++i) {
        const auto& pair = reference.pairs[i];
        auto same = [&](const auto& value) {
            return value.primary == pair.primary && value.secondary == pair.secondary;
        };
        const auto x = std::ranges::find(ledger.tracks(), pair.primary, &trajectory::Track::id);
        const auto y = std::ranges::find(ledger.tracks(), pair.secondary, &trajectory::Track::id);
        CHECK(same(indexed.pairs[i]));
        for (std::size_t s = 0; s < pair.records.size(); ++s) {
            const auto expected = pair.records[s].status;
            CHECK(indexed.pairs[i].records[s].status == expected);
            const auto actual = std::ranges::find_if(
                study.records, [&](const auto& v) { return same(v) && v.slab == s; });
            if (actual != study.records.end()) {
                ++rows;
                const bool supported =
                    x->arcs[s].covariance_status == trajectory::Status::available &&
                    y->arcs[s].covariance_status == trajectory::Status::available;
                CHECK(actual->status == expected && actual->covariance_supported == supported);
            } else {
                CHECK(expected == fleet::Status::outside);
                const auto proof = std::ranges::find_if(
                    study.proofs, [&](const auto& p) { return p.first <= s && s < p.end; });
                const auto a = std::ranges::find(proof->hulls, pair.primary, &Hull::id);
                const auto b = std::ranges::find(proof->hulls, pair.secondary, &Hull::id);
                CHECK(a->bounded && b->bounded);
                // Independently check the public certificate using signed component differences.
                bool separated = false;
                for (unsigned j = 0; j < 3; ++j)
                    separated |=
                        std::max(a->low[j] - b->high[j], b->low[j] - a->high[j]) > proof->radius_m;
                CHECK(separated);
            }
        }
        auto position = [&](const Point& p, const schedule::Cell& c, double u) {
            CHECK(p.low == ledger.edges()[c.slab] && p.high == ledger.edges()[c.slab + 1] &&
                  p.fraction == u);
        };
        std::size_t next = 0;
        for (const auto& actual : study.visits)
            if (same(actual)) {
                ++visits;
                CHECK(next < pair.detail.visits.size());
                if (next >= pair.detail.visits.size()) continue;
                const auto& visit = pair.detail.visits[next++];
                const auto& left = pair.detail.cells[visit.first_cell];
                const auto& right = pair.detail.cells[visit.end_cell - 1];
                CHECK(actual.confirmed == visit.confirmed);
                position(actual.begin, left, left.begin_fraction);
                position(actual.end, right, right.end_fraction);
            }
        CHECK(next == pair.detail.visits.size());
        for (const auto& boundary : pair.detail.boundaries)
            if (boundary.owner) {
                ++events;
                const auto event = std::ranges::find_if(study.events, [&](const auto& e) {
                    return same(e) && e.edge.time == boundary.time;
                });
                CHECK(event != study.events.end());
                if (event != study.events.end())
                    CHECK(event->edge.owner == boundary.owner &&
                          event->edge.before == boundary.before &&
                          event->edge.after == boundary.after &&
                          event->edge.impulse == boundary.impulse);
            }
    }
    CHECK(rows == study.records.size() && visits == study.visits.size() &&
          events == study.events.size());
}

/// @brief Ordered primary and secondary keys, preserving the protected role.
using Key = std::pair<std::uint64_t, std::uint64_t>;
/// @brief Reporting bins requiring risk work, regardless of their geometric disposition.
using Duties = std::map<Key, std::set<std::size_t>>;

/// @brief Retain the complete pair inventory of a dense geometric audit.
/// @param geometry Exhaustive or indexed result.
/// @return All reporting duties including geometric misses.
Duties duties(const orbital_fleet::Study& geometry) {
    Duties result;
    for (const auto& pair : geometry.pairs) {
        auto& bins = result[{pair.primary, pair.secondary}];
        for (std::size_t i = 0; i < pair.records.size(); ++i)
            CHECK(bins.insert(i).second);
    }
    return result;
}

/// @brief Recover the compressed duties from the independent separating certificates.
/// @param geometry Tiled geometric result.
/// @param focus Protected object, or all pairs in original source order.
/// @return Explicit and compressed reporting bins, with no risk screening.
Duties duties(const Study& geometry, std::optional<std::uint64_t> focus) {
    Duties result;
    for (const auto& r : geometry.records)
        CHECK(result[{r.primary, r.secondary}].insert(r.slab).second);
    std::size_t compressed{};
    for (const auto& proof : geometry.proofs) {
        for (const auto& a : proof.hulls) {
            if (focus && a.id != *focus) continue;
            for (const auto& b : proof.hulls) {
                if (focus ? a.id == b.id : &a >= &b) continue;
                auto& bins = result[{a.id, b.id}];
                for (auto i = proof.first; i < proof.end; ++i) {
                    if (bins.contains(i)) continue;
                    bool separated = false;
                    for (unsigned k = 0; k < 3; ++k)
                        separated |= a.low[k] - b.high[k] > proof.radius_m ||
                                     b.low[k] - a.high[k] > proof.radius_m;
                    CHECK(a.bounded && b.bounded && separated);
                    bins.insert(i);
                    ++compressed;
                }
            }
        }
    }
    CHECK(compressed == geometry.coverage.pruned);
    return result;
}

/// @brief Independently measured inward counts and failures on physical source intervals.
struct Risk {
    digest::Hash domain{}; ///< Pair revisions, models, one-sided data, knots and exact epochs.
    std::optional<double> count{}; ///< Whole-window expected inward entries when supported.
    double partial{};              ///< Sum over computed intervals only, never a probability.
    std::vector<std::tuple<Instant, Instant, ephemeris_pc::Status, std::optional<rates::Error>>>
        cells{}; ///< Exact interval roster and solver disposition.
    /// @brief Compare full source support, computed mass and unavailability.
    /// @param other Outcome recovered from another geometric traversal.
    /// @return True only for identical numerical and physical evidence.
    bool operator==(const Risk& other) const = default;
};
/// @brief Numerical evidence keyed by exact two-source identity under constant solver settings.
using Cache = std::map<digest::Hash, Risk>;
/// @brief Complete ordered risk inventory, including unresolved cases.
using Risks = std::map<Key, Risk>;

/// @brief Assess a pair on its original physical time grid, independently of geometric tiles.
/// @param ledger Fresh pair-local normalized view.
/// @return Entry evidence or retained missing support for each required interval.
Risk measure(const trajectory::Ledger& ledger) {
    ephemeris_pc::Options controls{};
    controls.max_spacing = 6s;
    controls.integration.max_step_s = 6.;
    controls.integration.surface.max_order = 128;
    const auto report =
        ephemeris_pc::evaluate(ledger, {1.}, encounter::Independent{}, controls).value();
    CHECK(report.identity == ledger.identity() && report.primary == ledger.tracks()[0].id &&
          report.secondary == ledger.tracks()[1].id);
    CHECK(report.segments.size() + 1 == ledger.edges().size());
    Risk result{report.identity, {}, report.covered_nc};
    if (report.total) {
        CHECK(!report.total->pc && report.total->nc == report.covered_nc);
        result.count = report.total->nc;
    }
    for (const auto& cell : report.segments) {
        CHECK(!cell.screened);
        result.cells.emplace_back(cell.begin, cell.end, cell.status, cell.fault);
    }
    return result;
}

/// @brief Compare each recovered roster to fixed source roles and independent support controls.
/// @param roster Duties reconstructed from the particular geometric audit.
/// @param sources Frozen source products.
/// @param request Six-second physical domain with no computational splits.
/// @param bins Number of required reporting bins per pair.
/// @param protected_only Whether D is the single protected primary.
/// @param[in,out] cache Reuse only unchanged two-source calculations with identical settings.
/// @return All pair dispositions, including unsupported pairs and remote entries.
Risks assess(const Duties& roster, std::span<const trajectory::Source> sources,
             const trajectory::Request& request, std::size_t bins, bool protected_only,
             Cache& cache) {
    const std::set<Key> all{{10, 5}, {10, 8}, {10, 2}, {10, 1}, {5, 8},
                            {5, 2},  {5, 1},  {8, 2},  {8, 1},  {2, 1}};
    const std::set<Key> focused{{2, 10}, {2, 5}, {2, 8}, {2, 1}};
    const auto& required = protected_only ? focused : all;
    CHECK(roster.size() == required.size());
    Risks result;
    for (const auto& [key, coverage] : roster) {
        CHECK(required.contains(key) && coverage.size() == bins && *coverage.rbegin() < bins);
        if (!required.contains(key)) continue;
        const auto [x, y] = key;
        const std::array pair{*std::ranges::find(sources, x, &trajectory::Source::id),
                              *std::ranges::find(sources, y, &trajectory::Source::id)};
        const auto ledger = trajectory::normalize(pair, table, request).value();
        const bool remote = key == Key{10, 1};
        // Reintegrate the pruned positive control on every alternative. Other unchanged
        // numerical duties can share one result only after checking their frozen identity.
        const auto found = cache.find(ledger.identity());
        const auto& r =
            result.emplace(key, remote || found == cache.end() ? measure(ledger) : found->second)
                .first->second;
        if (found == cache.end()) cache.emplace(ledger.identity(), r);
        CHECK(r.domain == ledger.identity());
        const bool missing = x == 2 || y == 2, gap = x == 8 || y == 8;
        CHECK(r.count.has_value() == (!missing && !gap));
        auto cursor = request.begin;
        for (const auto& [begin, end, status, error] : r.cells) {
            using enum ephemeris_pc::Status;
            CHECK(begin == cursor && begin < end);
            cursor = end;
            if (gap && begin >= at(2s) && end <= at(4s))
                CHECK(status == (x == 8 ? gap_primary : gap_secondary));
            else if (missing)
                CHECK(status == missing_covariance);
            else
                CHECK(status == integrated ||
                      (gap && status == rate_failure && error == rates::Error::numerical_range));
        }
        CHECK(cursor == request.end);
        if (remote) {
            // On the entire unit sphere the mean-to-surface distance is below 107 m.
            // Opposite normals give an inward speed average at least that of a
            // centered N(0,2) velocity. Multiply by area and six seconds.
            constexpr double variance = 5001., pi = std::numbers::pi;
            const double lower = 6. * 4. * pi * std::exp(-107. * 107. / (2. * variance)) /
                                 (std::pow(2. * pi * variance, 1.5) * std::sqrt(pi));
            CHECK(lower > 1.e-6 && r.count && *r.count >= lower);
        }
    }
    return result;
}

/// @brief Generate mixed source support with a true impulse, a gap and missing covariance.
/// @param seed Stable offset seed.
/// @param rotating Include changing dimensions and attitude at knot-aligned epochs.
/// @param[in,out] cache Frozen, pair-local entry evidence under the same model.
/// @param wide Include the high-variance remote control and assess every pair separately.
void catalog(std::uint32_t seed, bool rotating, Cache& cache, bool wide) {
    std::mt19937 generator(seed);
    const auto offset = static_cast<double>(generator() % 100u) * .001;
    auto a = product("A", {block(0, 3, 3, zero), block(3, 6, 3, [](double t) {
                               return io::State{{.25 * (t - 3.), 0., 0.}, {.25, 0., 0.}};
                           })});
    auto b = product("B", {block(0, 6, 2, [&](double t) {
                         return io::State{{(t - 1.) * (t - 5.), offset, 0.}, {2. * t - 6., 0., 0.}};
                     })});
    auto remote = [](double t) { return io::State{{100. + t, 0., 0.}, {1., 0., 0.}}; };
    auto c = product("C", {block(0, 2, 1, remote), block(4, 6, 1, remote)});
    const auto d = product("D", {block(0, 6, 3, [&](double t) {
                               return io::State{{t - 3., offset, 0.}, {1., 0., 0.}};
                           })});
    auto e = product("E", {block(0, 6, 6, remote)});
    for (auto* object : {&a, &b, &c, &e})
        for (auto& segment : object->segments) {
            Covariance6 value{};
            for (unsigned k = 0; k < 6; ++k)
                value[k][k] = wide && object == &e && k < 3 ? 5000. : 1.;
            for (const auto& sample : segment.samples)
                segment.covariances.push_back({sample.epoch, io::Frame::gcrf, value});
        }
    const std::array impulses{at(3s)};
    const std::array sources{trajectory::Source{a, 10, 1, {}, exact, bounds_id, impulses},
                             trajectory::Source{b, 5, 1, {}, exact, bounds_id},
                             trajectory::Source{c, 8, 1, {}, exact, bounds_id},
                             trajectory::Source{d, 2, 1, {}, exact, bounds_id},
                             trajectory::Source{e, 1, 1, {}, exact, bounds_id}};
    trajectory::Request request{at(0s), at(6s), io::Frame::gcrf, 6s};
    const auto ledger = trajectory::normalize(sources, table, request).value();
    const auto bins = ledger.edges().size() - 1;
    std::vector<std::optional<schedule::Sweep>> volumes(bins, unit);
    if (rotating) {
        const schedule::Sweep rotation{screen::Box{{.3, 1.3, 2.}},
                                       screen::Box{{.4, 1.5, 2.}},
                                       {1., 0., 0., 0.},
                                       {.7071067811865476, 0., 0., .7071067811865476},
                                       .001,
                                       .001};
        std::ranges::fill(volumes, rotation);
    }
    if (seed % 2) volumes[1].reset();
    for (auto id : {0u, 2u}) {
        const std::optional<std::uint64_t> focus =
            id ? std::optional<std::uint64_t>{id} : std::nullopt;
        const orbital_fleet::Plan ordinary{ledger, volumes, volume_id, options, focus};
        const auto reference =
            orbital_fleet::scan(ordinary, orbital_fleet::Mode::exhaustive).value();
        const auto indexed = orbital_fleet::scan(ordinary).value();
        Risks oracle;
        if (wide) {
            oracle = assess(duties(reference), sources, request, bins, focus.has_value(), cache);
            CHECK(assess(duties(indexed), sources, request, bins, focus.has_value(), cache) ==
                  oracle);
        }
        for (auto width : {1u, 2u, 3u, 16u}) {
            const auto roster = prepare({sources, table, request, ledger.edges(), volumes,
                                         volume_id, options, width, focus})
                                    .value();
            const auto result = roster.scan().value();
            compare(ledger, reference, indexed, result);
            if (wide) {
                const auto risk =
                    assess(duties(result, focus), sources, request, bins, focus.has_value(), cache);
                CHECK(risk == oracle);
                if (!focus && seed % 2 == 0) {
                    CHECK(std::ranges::none_of(result.records, [](const auto& row) {
                        return row.primary == 10 && row.secondary == 1;
                    }));
                    CHECK(risk.contains({10, 1}) && risk.at({10, 1}).count);
                }
            }
            CHECK(!result.proofs.front().hulls[3].covariance_supported);
        }
    }
    // Omit internal OEM knots from reporting. Fixed shapes can still use pair-local splits.
    const std::array coarse{at(0s), at(3s), at(6s)};
    std::array<std::optional<schedule::Sweep>, 2> constant{volumes[0], volumes[0]};
    const Plan coarse_plan{sources, table, request, coarse, constant, volume_id, options, 1};
    if (rotating)
        CHECK(!prepare(coarse_plan));
    else {
        const auto audit = prepare(coarse_plan).value().scan().value();
        CHECK(audit.coverage.total == 20 && audit.coverage.missing == 8);
        if (wide) {
            const auto coarse_risk = assess(duties(audit, {}), sources, request, 2, false, cache);
            const auto full = orbital_fleet::scan({ledger, volumes, volume_id, options},
                                                  orbital_fleet::Mode::exhaustive)
                                  .value();
            CHECK(coarse_risk == assess(duties(full), sources, request, bins, false, cache));
        }
        CHECK(std::ranges::count_if(audit.visits, [](auto& v) {
                  return v.primary == 10 && v.secondary == 2 && v.confirmed;
              }) == 1);
        CHECK(std::ranges::count_if(audit.events, [](auto& event) {
                  return event.primary == 10 && event.secondary == 2 && event.edge.impulse &&
                         event.edge.time == at(3s) && event.edge.owner == 0;
              }) == 1);
    }
}

/// @brief Exercise roster authentication, deterministic order and incomplete job rejection.
void shards() {
    auto a = polynomial("A", zero);
    auto b = polynomial("B", [](double t) { return io::State{{t - 3., 0., 0.}, {1., 0., 0.}}; });
    auto c = polynomial("C", [](double) { return io::State{{.2, 0., 0.}, {}}; });
    auto moved = polynomial("B", [](double) { return io::State{{300., 0., 0.}, {}}; });
    const std::array sources{trajectory::Source{a, 4, 1, {}, exact, bounds_id},
                             trajectory::Source{b, 2, 1, {}, exact, bounds_id},
                             trajectory::Source{c, 7, 1, {}, exact, bounds_id}};
    const trajectory::Request request{at(0s), at(6s), io::Frame::gcrf, 6s};
    const std::array edges{at(0s), at(1s), at(2s), at(3s), at(4s), at(5s), at(6s)};
    const std::vector<std::optional<schedule::Sweep>> shapes(6, unit);
    Plan plan{sources, table, request, edges, shapes, volume_id, options, 1};
    // A source that the trajectory index rejects is named, with the reason it gave.
    auto empty = c;
    empty.segments.clear();
    const std::array damaged{sources[0], sources[1],
                             trajectory::Source{empty, 7, 1, {}, exact, bounds_id}};
    auto unusable = plan;
    unusable.sources = damaged;
    const auto refused = prepare(unusable);
    const auto* source = refused ? nullptr : std::get_if<trajectory::Issue>(&refused.error());
    CHECK(source && *source == trajectory::Error::invalid_product && source->object == 7);
    auto tasks = prepare(plan).value();
    const auto serial = tasks.scan().value();
    CHECK(tasks.size() == 6 && serial.coverage.total == 18 && serial.visits.size() == 3);
    CHECK(tasks.run(6).error() == Failure{Error::invalid_tile});
    // Directed rounding stops the scheduler. The tile reports that fault and not a bad plan.
    const auto rounding = std::fegetround();
    if (std::fesetround(FE_DOWNWARD) == 0) {
        const auto unsupported = tasks.run(0);
        const auto whole = tasks.scan();
        const auto planned = prepare(plan);
        CHECK(std::fesetround(rounding) == 0);
        CHECK(!planned && planned.error() == Failure{schedule::Error::unsupported_environment});
        CHECK(!unsupported &&
              unsupported.error() == Failure{schedule::Error::unsupported_environment});
        CHECK(!whole && whole.error() == Failure{schedule::Error::unsupported_environment});
    }
    std::vector<Packet> packets;
    for (std::size_t i = tasks.size(); i-- > 0;)
        packets.push_back(tasks.run(i).value());
    CHECK(tasks.join(packets).value().identity == serial.identity);
    std::mt19937 random(713);
    std::shuffle(packets.begin(), packets.end(), random);
    const auto duplicate = tasks.run(packets.front().ordinal).value();
    packets.push_back(duplicate);
    CHECK(tasks.join(packets).value().identity == serial.identity);
    packets.back().proof.hulls.front().low[0] += 1.;
    CHECK(tasks.join(packets).error() == Failure{Error::conflict});
    packets.pop_back();
    auto altered = packets;
    altered[1].records.clear();
    CHECK(tasks.join(altered).error() == Failure{Error::conflict});
    auto missing = packets;
    missing.erase(missing.begin() + 2);
    CHECK(tasks.join(missing).error() == Failure{Error::missing});
    const std::array overlay{trajectory::Source{moved, 2, 2, {}, exact, bounds_id}};
    const auto revised = tasks.overlay(overlay).value();
    CHECK(!revised.overlay(overlay) && revised.identity() != tasks.identity());
    CHECK(revised.scan().value().visits.size() == 1);
    altered = packets;
    altered[0] = revised.run(packets[0].ordinal).value();
    CHECK(tasks.join(altered).error() == Failure{Error::stale});
    unsigned replayed = 0;
    CHECK(tasks.join(packets, [&] { return replayed++ == 2; }).error() ==
          Failure{Error::interrupted});
    CHECK(tasks.join(packets).value().identity == serial.identity);
    plan.max_pair_tiles = 1;
    CHECK(prepare(plan).value().scan().error() == Failure{Error::budget});
    plan.request.max_intervals = 0;
    CHECK(!prepare(plan));
    std::cout << "jobs=6 retry_jobs=1 interrupted_after=2 replay_jobs=6 identity="
              << digest::hex(serial.identity) << '\n';
}

/// @brief Convert a synthetic offset through a fixed, pinned leap schedule.
/// @param t Signed elapsed seconds since the origin.
/// @return Normalized UTC label spanning day boundaries.
io::Utc utc(seconds t) {
    const auto d = floor<days>(t);
    return {year_month_day{sys_days{origin} + d}, t - d};
}

/// @brief Exercise a known crossing in a sparse synthetic population of translated circular paths.
/// @param bins Number of 120-second reporting bins.
/// @param count Number of distinct products.
/// @param stagger Offset individual OEM sample epochs by integral seconds.
/// @param focus Protect object one instead of traversing the full population.
void stress(std::size_t bins, std::size_t count, bool stagger, bool focus) {
    constexpr std::size_t width = 16;
    const auto jobs = (bins + width - 1) / width;
    const auto population = focus ? count - 1 : count * (count - 1) / 2;
    const auto source_bytes = count * (bins + 2) * (sizeof(io::Sample) + 2 * sizeof(Instant));
    const auto certificate_bytes = count * jobs * sizeof(Hull);
    std::cout << "preflight samples_and_axes=" << source_bytes
              << " hull_output=" << certificate_bytes
              << " dense_arc_payload_avoided=" << count * bins * sizeof(trajectory::Arc)
              << std::endl;
    if (source_bytes + certificate_bytes > 1'300'000'000) {
        CHECK(false);
        return;
    }
    constexpr std::array changes{io::Offset{2019y / December / 30, 37s}};
    const io::OffsetTable coverage{changes, 2020y / January / 6};
    constexpr double r = 7'278'000.;
    const double motion = std::sqrt(3.986004418e14 / (r * r * r));
    const auto error = schedule::hermite_error(120., 8.5e-6, 5.e-6, 5.e-9, 5.e-6).value();
    const auto bound = digest::sha256(
        "circular Hermite r=7278000 mu=398600441800000 h=120 bound=8.5e-6,5e-6,5e-9,5e-6");
    const auto start = steady_clock::now();
    std::vector<Instant> times;
    for (std::size_t i = 0; i <= bins; ++i)
        times.push_back(io::resolve(utc(seconds{120} * i), coverage).value());
    const double mid = double(bins / 2) * 120.;
    std::vector<io::Oem> products(count);
    std::vector<trajectory::Source> sources;
    sources.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        auto& object = products[i];
        object.object_id = "sat-" + std::to_string(i + 1);
        auto& block = object.segments.emplace_back();
        block.frame = io::Frame::gcrf;
        block.interpolation = "HERMITE";
        block.degree = 3;
        block.samples.reserve(bins + 2);
        const int phase = stagger ? int(i % 120) : 0;
        for (int k = 0; k <= int(bins) + (phase != 0); ++k) {
            const auto time = k * 120 - phase;
            const auto x = r * std::cos(motion * time), y = r * std::sin(motion * time);
            const auto z = i == 0 ? 0. : i == 1 ? .5 * (time - mid) : 100000. + 1500. * double(i);
            block.samples.push_back(
                {utc(seconds{time}), {{x, y, z}, {-motion * y, motion * x, i == 1 ? .5 : 0.}}});
        }
        block.start = block.samples.front().epoch;
        block.stop = block.samples.back().epoch;
        sources.push_back({object, i + 1, 1, {}, error, bound});
    }
    const schedule::Sweep volume{screen::Sphere{50.}, screen::Sphere{50.}};
    std::vector<std::optional<schedule::Sweep>> shapes(bins, volume);
    trajectory::Request request{times.front(), times.back(), io::Frame::gcrf, 120s, bins + 64};
    Plan plan{sources, coverage, request, times, shapes, volume_id, {.5, 14, 1023}, width, {}, 128};
    if (focus) plan.protected_id = 1;
    const auto generated = steady_clock::now();
    const auto tasks = prepare(plan).value();
    const auto ready = steady_clock::now();
    std::vector<steady_clock::time_point> markers;
    markers.reserve(jobs + 1);
    auto result = tasks
                      .scan([&] {
                          markers.push_back(steady_clock::now());
                          return false;
                      })
                      .value();
    const auto end = steady_clock::now();
    std::vector<double> latency;
    for (std::size_t i = 1; i < markers.size(); ++i)
        latency.push_back(duration<double, std::milli>(markers[i] - markers[i - 1]).count());
    std::ranges::sort(latency);
    CHECK(jobs == latency.size());
    const auto& c = result.coverage;
    CHECK(c.total == population * bins);
    CHECK(c.total == c.tested + c.pruned &&
          c.total == c.outside + c.hits + c.unresolved + c.missing + c.faults);
    CHECK(c.hits == 2 && !c.faults && !c.missing);
    CHECK(result.visits.size() == 1 && result.visits.front().confirmed &&
          result.visits.front().primary == 1 && result.visits.front().secondary == 2);
    CHECK(result.proofs.size() == jobs && result.records.size() == c.tested);
    const auto retained =
        certificate_bytes + jobs * sizeof(Proof) + result.records.size() * sizeof(Record) +
        result.visits.size() * sizeof(Visit) + result.events.size() * sizeof(Event);
    const auto cost = duration<double>(end - ready).count();
    std::cout << "objects=" << count << " bins=" << bins << " stagger=" << stagger
              << " protected=" << focus << " threads=1 precision=binary64 pairs=" << population
              << " input=" << digest::hex(tasks.identity())
              << " result=" << digest::hex(result.identity) << '\n'
              << "duties=" << c.total << " pruned=" << c.pruned << " tested=" << c.tested
              << " outside=" << c.outside << " hits=" << c.hits
              << " visits=" << result.visits.size() << " missing=" << c.missing
              << " faults=" << c.faults << " unresolved=" << c.unresolved
              << " retries=0 active_tiles=1 width=" << width << " jobs=" << jobs
              << " output_bytes=" << retained
              << " bytes_per_duty=" << double(retained) / double(c.total) << '\n'
              << "generate_s=" << duration<double>(generated - start).count()
              << " prepare_s=" << duration<double>(ready - generated).count() << " scan_s=" << cost
              << " median_ms=" << latency[(jobs - 1) / 2]
              << " p95_ms=" << latency[(95 * jobs - 1) / 100]
              << " duties_per_s=" << double(c.total) / cost << std::endl;
}
} // namespace

/// @brief Select one bounded test or the optional stress workload.
/// @param argc Number of arguments.
/// @param argv Test selector and optional workload parameters.
/// @return Nonzero on any regression or unrecognized argument.
int main(int argc, char** argv) {
    if (argc < 2) return 2;
    const std::string_view select = argv[1];
    if (select == "--exact") {
        exact_cases();
        native_tiles();
        Cache cache;
        for (auto seed : {7u, 22u, 100u})
            for (auto rotation : {false, true}) {
                // Retain the original unit-covariance geometry corpus as a separate control.
                catalog(seed, rotation, cache, false);
                catalog(seed, rotation, cache, true);
            }
    } else if (select == "--shards")
        shards();
    else if (select == "--orbital" && (argc == 2 || argc == 6)) {
        if (argc == 2) {
            for (bool stagger : {false, true})
                for (bool focus : {false, true})
                    stress(2160, 4000, stagger, focus);
        } else {
            auto bins = std::stoul(argv[2]);
            auto objects = std::stoul(argv[3]);
            if (bins < 4 || bins > 2160 || objects < 2 || objects > 4000) return 2;
            stress(bins, objects, std::stoi(argv[4]) != 0, std::stoi(argv[5]) != 0);
        }
    } else
        return 2;
    return finish();
}
