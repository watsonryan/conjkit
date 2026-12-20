/**
 * @file rescreen.cpp
 * @brief Verify complete fleet coverage and nominal comparisons for replacement trajectories.
 * @author Watson
 */
#include <conjkit/rescreen.hpp>

#include "reporting/check.hpp"

#include <algorithm>
#include <array>
#include <initializer_list>
#include <limits>
#include <utility>

namespace {
using namespace conjkit;
using fleet::Status;
using rescreen::Change;
using rescreen::Variant;
/// @brief Three independent slab starts in a common inertial frame.
using States = std::array<std::optional<CartesianState>, 3>;

/**
 * @brief Create one state for the synthetic fleet.
 * @param x Initial position on the X axis in meters.
 * @param vx Velocity on the X axis in meters per second.
 * @param y Initial position on the Y axis in meters.
 * @return Cartesian state with all other components zero.
 */
CartesianState state(double x, double vx = 0, double y = 0) {
    return {{x, y, 0}, {vx, 0, 0}};
}

/**
 * @brief Verify identity and every geometric diagnostic against exhaustive screening.
 * @param actual Retained record from the re-screen.
 * @param direct Matching exhaustive fleet record.
 */
void compare(const fleet::Record& actual, const fleet::Record& direct) {
    CHECK(actual.primary == direct.primary);
    CHECK(actual.secondary == direct.secondary);
    CHECK(actual.slab == direct.slab);
    CHECK(actual.status == direct.status);
    CHECK(actual.fault == direct.fault);
    CHECK(actual.pass.has_value() == direct.pass.has_value());
    if (!actual.pass || !direct.pass) return;
    const auto& a = *actual.pass;
    const auto& b = *direct.pass;
    CHECK(a.tca_s == b.tca_s && a.miss_m == b.miss_m);
    CHECK(a.plateau == b.plateau && a.contact == b.contact);
    CHECK(a.closest_window.begin_s == b.closest_window.begin_s);
    CHECK(a.closest_window.end_s == b.closest_window.end_s);
    CHECK(a.window.has_value() == b.window.has_value());
    if (a.window && b.window) {
        CHECK(a.window->begin_s == b.window->begin_s);
        CHECK(a.window->end_s == b.window->end_s);
    }
}

/**
 * @brief Screen every pair-slab and verify index totals and accounting identities.
 * @param plan Original or replacement single-primary query.
 * @param coverage Summary returned for the corresponding scenario.
 * @param retained Count of individual records in that scenario.
 * @return Exhaustive records ordered by slab and secondary ID, including outside rows.
 */
std::vector<fleet::Record> exhaustive(const fleet::Plan& plan, const index::Coverage& coverage,
                                      std::size_t retained) {
    std::vector<fleet::Record> direct((plan.tracks.size() - 1) * (plan.edges_s.size() - 1));
    auto page = fleet::scan(plan, 0, direct);
    CHECK(page && page->used == direct.size());
    if (!page) return {};
    CHECK(coverage.total == page->total);
    CHECK(coverage.total == coverage.tested + coverage.pruned);
    CHECK(coverage.total == coverage.outside + retained);
    CHECK(coverage.outside == page->outside);
    CHECK(coverage.hits == page->hits);
    CHECK(coverage.unresolved == page->unresolved);
    CHECK(coverage.faults == page->faults);
    CHECK(coverage.missing == page->missing);
    std::ranges::sort(direct, {},
                      [](const fleet::Record& row) { return std::pair{row.slab, row.secondary}; });
    return direct;
}

/**
 * @brief Check all nominal and replacement outputs against the exhaustive catalog.
 * @param plan Nominal fleet and grid of closed time slabs.
 * @param variants Complete protected-object replacements in requested order.
 * @param result Re-screen output under test.
 */
void verify(const fleet::Plan& plan, std::span<const Variant> variants,
            const rescreen::Result& result) {
    CHECK(result.protected_id == plan.protected_id);
    CHECK(std::ranges::equal(result.edges_s, plan.edges_s));
    CHECK(result.volume.index() == plan.volume.index());
    std::vector<std::uint64_t> ids;
    for (const auto& track : plan.tracks)
        if (track.id != plan.protected_id) ids.push_back(track.id);
    std::ranges::sort(ids);
    CHECK(result.secondary_ids == ids);
    const auto& nominal = result.nominal;
    const auto reference = exhaustive(plan, nominal.coverage, nominal.candidates.size());
    std::size_t j = 0;
    for (const auto& row : reference) {
        if (row.status == Status::outside) continue;
        CHECK(j < nominal.candidates.size());
        if (j < nominal.candidates.size()) compare(nominal.candidates[j++], row);
    }
    CHECK(j == nominal.candidates.size());
    CHECK(variants.size() == result.variants.size());
    if (variants.size() != result.variants.size()) return;
    for (std::size_t i = 0; i < variants.size(); ++i) {
        const auto& scenario = result.variants[i];
        CHECK(scenario.id == variants[i].id);
        CHECK(scenario.candidate_id == variants[i].candidate_id);
        auto query = plan;
        std::vector<fleet::Track> tracks(plan.tracks.begin(), plan.tracks.end());
        for (auto& track : tracks)
            if (track.id == plan.protected_id) track = variants[i].replacement;
        query.tracks = tracks;
        const auto current = exhaustive(query, scenario.coverage, scenario.retained.size());
        CHECK(current.size() == reference.size());
        if (current.size() != reference.size()) return;
        j = 0;
        std::size_t added = 0;
        for (std::size_t k = 0; k < current.size(); ++k) {
            if (current[k].status == Status::outside) continue;
            CHECK(j < scenario.retained.size());
            if (j >= scenario.retained.size()) return;
            const auto& row = scenario.retained[j++];
            compare(row.record, current[k]);
            CHECK(row.nominal_status == reference[k].status);
            if (current[k].status != Status::hit)
                CHECK(row.change == Change::unconfirmed);
            else if (reference[k].status == Status::outside) {
                CHECK(row.change == Change::introduced_hit);
                ++added;
            } else if (reference[k].status == Status::hit)
                CHECK(row.change == Change::repeated_hit);
            else
                CHECK(row.change == Change::unknown_history);
        }
        CHECK(j == scenario.retained.size());
        CHECK(scenario.new_hits == added);
    }
}

/// @brief A replacement avoids an old secondary but encounters a previously pruned one.
void alternate_encounters() {
    std::array edges{20., 30., 40., 50.};
    const States nominal{state(0), state(0), std::nullopt};
    const States first{state(0), state(0), state(0)};
    const States second{state(10), state(10), state(10)};
    const States third{state(20), state(20), state(20)};
    const States far{state(100), state(100), state(100)};
    const States incomplete{std::nullopt, state(200), state(200)};
    const States diverted{state(0), state(6, 1), state(20)};
    const States dispersed{state(30), state(10), std::nullopt};
    std::array tracks{fleet::Track{33, third},   fleet::Track{11, first},
                      fleet::Track{16, nominal}, fleet::Track{22, second},
                      fleet::Track{77, far},     fleet::Track{9, incomplete}};
    std::array variants{Variant{101, 42, {16, dispersed}}, Variant{42, {}, {16, diverted}},
                        Variant{7, {}, {16, nominal}}};
    fleet::Plan plan{edges, tracks, screen::Sphere{1}, 16};
    auto output = rescreen::scan(plan, variants);
    CHECK(output);
    if (!output) return;
    verify(plan, variants, *output);
    CHECK(output->nominal.coverage.pruned > 0);
    CHECK(output->nominal.coverage.hits == 2);
    CHECK(output->nominal.coverage.missing == 6);
    if (output->variants.size() != 3) return;
    const auto& candidate = output->variants[1];
    CHECK(candidate.coverage.hits == 3);
    CHECK(candidate.new_hits == 1);
    CHECK(output->variants[0].new_hits == 1);
    CHECK(output->variants[2].new_hits == 0);
    CHECK(candidate.retained.size() == 4);
    if (candidate.retained.size() != 4) return;
    CHECK(candidate.retained[0].record.status == Status::gap);
    CHECK(candidate.retained[1].change == Change::repeated_hit);
    const auto& added = candidate.retained[2];
    CHECK(added.record.secondary == 22 && added.record.slab == 1);
    CHECK(added.change == Change::introduced_hit);
    CHECK(added.record.pass && added.record.pass->tca_s == 4.);
    CHECK(candidate.retained[3].nominal_status == Status::gap);
    CHECK(candidate.retained[3].change == Change::unknown_history);
    CHECK(tracks[2].states.data() == nominal.data());
    std::ranges::reverse(tracks);
    std::ranges::reverse(variants);
    for (const auto& volume : std::array<screen::Volume, 3>{
             screen::Sphere{1}, screen::Box{{1, 2, 3}}, screen::Ellipsoid{{3, 1, 2}}}) {
        plan.volume = volume;
        auto again = rescreen::scan(plan, variants);
        CHECK(again);
        if (again) verify(plan, variants, *again);
    }
    edges[0] = -1;
    CHECK(output->edges_s.front() == 20.);
}

/// @brief Inconclusive nominal evidence cannot establish the novelty of a new contact.
void uncertain_history() {
    const std::array edges{0., 1., 2., 3.};
    const States bad{state(std::numeric_limits<double>::quiet_NaN()), state(0.6, 0, 0.8),
                     std::nullopt};
    const States at_origin{state(0), state(0), state(0)};
    const States far{state(100), state(100), state(100)};
    const std::array tracks{fleet::Track{2, bad}, fleet::Track{1, at_origin}};
    const std::array variants{Variant{1, {}, {2, at_origin}}, Variant{2, 1, {2, bad}},
                              Variant{3, {}, {2, far}}};
    const fleet::Plan plan{edges, tracks, screen::Sphere{1}, 2};
    auto result = rescreen::scan(plan, variants);
    CHECK(result);
    if (!result) return;
    verify(plan, variants, *result);
    if (result->variants.size() != 3) return;
    CHECK(result->variants[0].coverage.hits == 3);
    CHECK(result->variants[0].new_hits == 0);
    CHECK(result->variants[1].coverage.faults == 1);
    CHECK(result->variants[1].coverage.unresolved == 1);
    CHECK(result->variants[1].coverage.missing == 1);
    CHECK(result->variants[2].retained.empty());
    for (const auto& row : result->variants[0].retained)
        CHECK(row.change == Change::unknown_history);
}

/// @brief Preserve both sides of a shared endpoint and count changes by pair and slab.
void closed_endpoints() {
    const std::array edges{0., 1., 2., 3.};
    const States primary{state(10), state(10), state(10)};
    const States secondary{state(0), state(0), state(0)};
    const States grazing{state(2, -1), state(1, 1), state(10)};
    const States crossing{state(1.5, -1), state(0.5, 1), state(10)};
    const std::array tracks{fleet::Track{1, primary}, fleet::Track{2, secondary}};
    const std::array variants{Variant{1, {}, {1, crossing}}, Variant{2, 1, {1, grazing}}};
    const fleet::Plan plan{edges, tracks, screen::Sphere{1}, 1};
    auto result = rescreen::scan(plan, variants);
    CHECK(result);
    if (!result) return;
    verify(plan, variants, *result);
    CHECK(result->nominal.candidates.empty());
    if (result->variants.size() != 2) return;
    CHECK(result->variants[0].new_hits == 2);
    // Rounding at exact tangency can leave one side unresolved. Both slabs must survive.
    CHECK(result->variants[1].retained.size() == 2);
    CHECK(result->variants[1].coverage.hits + result->variants[1].coverage.unresolved == 2);
    CHECK(result->variants[1].new_hits == result->variants[1].coverage.hits);
}

/// @brief Reject invalid structure across the whole study, including later alternatives.
void invalid_studies() {
    using rescreen::Error;
    const std::array edges{0., 1., 2., 3.};
    const States states{};
    const std::array tracks{fleet::Track{1, states}, fleet::Track{2, states}};
    fleet::Plan plan{edges, tracks, screen::Sphere{1}, 1};
    const Variant candidate{23, {}, {1, states}};
    const Variant dispersion{24, 23, {1, states}};
    auto reject = [&](const rescreen::Failure& reason, std::initializer_list<Variant> variants) {
        auto result = rescreen::scan(plan, {variants.begin(), variants.size()});
        CHECK(!result && result.error() == reason);
    };
    reject(Error::empty_variants, {});
    reject(Error::invalid_id, {candidate, {0, {}, {1, states}}});
    reject(Error::duplicate_id, {candidate, dispersion, candidate});
    reject(Error::duplicate_id, {candidate, {23, 23, {1, states}}});
    reject(Error::bad_parent, {dispersion});
    reject(Error::bad_parent, {candidate, {24, 24, {1, states}}});
    reject(Error::bad_parent, {candidate, {24, 0, {1, states}}});
    reject(Error::bad_parent, {candidate, dispersion, {25, 24, {1, states}}});
    reject(Error::wrong_object, {candidate, {24, 23, {2, states}}});
    reject(Error::wrong_size, {candidate, {24, 23, {1, std::span(states).first(2)}}});
    plan.protected_id.reset();
    reject(Error::protected_required, {candidate});
    plan.protected_id = 8;
    reject(fleet::Error::invalid_catalog, {candidate});
    plan.protected_id = 1;
    plan.volume = screen::Sphere{0};
    reject(fleet::Error::invalid_volume, {candidate});
    plan.volume = screen::Sphere{1};
    const std::array bad_edges{0., 1., 1., 2.};
    plan.edges_s = bad_edges;
    reject(fleet::Error::invalid_grid, {candidate});
    plan.edges_s = edges;
    const std::array duplicates{tracks[0], tracks[0]};
    plan.tracks = duplicates;
    reject(fleet::Error::invalid_catalog, {candidate});
}
} // namespace

/**
 * @brief Exercise fleet replacements, incomplete data and study validation.
 * @return Zero when all regression checks pass.
 */
int main() {
    alternate_encounters();
    uncertain_history();
    closed_endpoints();
    invalid_studies();
    return finish();
}
