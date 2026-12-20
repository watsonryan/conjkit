/**
 * @file rescreen.cpp
 * @brief Verify complete fleet coverage and nominal comparisons for replacement trajectories.
 * @author Watson
 */
#include <conjkit/rescreen.hpp>

#include "reporting/check.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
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

/// @brief Preserve grazing contacts when additional report times split a supplied linear arc.
void translated_contacts() {
    constexpr double ulp = 0x1p-30, radius = 1000.;
    const std::array<screen::Volume, 3> volumes{screen::Sphere{radius},
                                                screen::Box{{radius, radius, radius}},
                                                screen::Ellipsoid{{radius, radius, radius}}};
    for (double origin : {0., 7'000'000., -7'000'000.})
        for (double epoch : {0., 0x1p32, -0x1p32})
            for (double displacement : {0., 0x1p-10})
                for (bool refine : {false, true}) {
                    const std::array times{epoch, epoch + 4.};
                    const std::array<std::optional<CartesianState>, 1> a{
                        CartesianState{{0., origin, 0.}, {-7500., 3 * ulp / 8, 0.}}};
                    const std::array<std::optional<CartesianState>, 1> b{
                        CartesianState{{-30000., origin + radius + displacement + ulp, 0.},
                                       {7500., -3 * ulp / 8, 0.}}};
                    const std::array<std::optional<CartesianState>, 1> replacement{
                        CartesianState{{0., origin + displacement, 0.}, {-7500., 3 * ulp / 8, 0.}}};
                    const std::array tracks{fleet::Track{2, b}, fleet::Track{1, a}};
                    const std::array variants{Variant{3, {}, {1, replacement}}};
                    const std::array cuts{epoch + (refine ? 2.5 : 1.), epoch + 1.,
                                          epoch + (refine ? .5 : 1.)};
                    for (const auto& volume : volumes) {
                        auto study =
                            rescreen::scan_split({times, tracks, volume, 1}, variants, cuts);
                        CHECK(study);
                        if (!study) continue;
                        const auto& nominal = study->nominal;
                        const auto& scenario = study->variants.front();
                        CHECK(nominal.coverage.hits == (displacement == 0.));
                        CHECK(scenario.coverage.hits == 1);
                        CHECK(scenario.new_hits == (displacement != 0.));
                        CHECK(scenario.coverage.total == scenario.coverage.outside + 1);
                        CHECK(scenario.retained.size() == 1);
                        if (scenario.retained.empty()) continue;
                        const auto& hit = scenario.retained.front().record;
                        CHECK(study->edges_s[hit.slab] == epoch + 1.);
                        CHECK(hit.pass && hit.pass->contact == screen::Contact::intersects);
                        // At epoch+2 the exact relative components are (0, radius-ulp/2, 0).
                        CHECK(hit.pass && hit.pass->miss_m <= radius - ulp / 2);
                        CHECK(hit.pass && hit.pass->window && hit.pass->window->begin_s <= 1. &&
                              hit.pass->window->end_s >= 1.);
                    }
                }
}

/// @brief Check one-meter clearance and penetration on a grid with five additional report times.
void displaced_controls() {
    constexpr double u = 0x1p-30, radius = 1000., altitude = 7'000'000.;
    const std::array times{0., 4.};
    const std::array<std::optional<CartesianState>, 1> a{
        CartesianState{{0., altitude, 0.}, {-7500., 3 * u / 8, 0.}}};
    const std::array<std::optional<CartesianState>, 1> shifted{
        CartesianState{{0., altitude + 4., 0.}, {-7500., 3 * u / 8, 0.}}};
    for (double clearance : {-1., 1.}) {
        const std::array<std::optional<CartesianState>, 1> b{CartesianState{
            {-30000., altitude + radius + u + clearance, 0.}, {7500., -3 * u / 8, 0.}}};
        const std::array tracks{fleet::Track{1, a}, fleet::Track{2, b}};
        const std::array variants{Variant{3, {}, {1, a}}, Variant{4, 3, {1, shifted}}};
        const fleet::Plan plan{times, tracks, screen::Sphere{radius}, 1};
        const auto result =
            rescreen::scan_split(plan, variants, std::array{.25, .5, 1., 2.5, 3.}).value();
        const auto& nominal = result.nominal.coverage;
        const auto& neutral = result.variants.at(0);
        const auto& introduced = result.variants.at(1);
        CHECK(rescreen::scan(plan, variants).value().nominal.coverage.hits == (clearance < 0));
        CHECK(nominal.hits == (clearance < 0) && !nominal.missing && !nominal.faults &&
              !nominal.unresolved);
        CHECK(neutral.coverage.hits == nominal.hits && neutral.coverage.outside == nominal.outside);
        CHECK(!neutral.new_hits && !neutral.coverage.unresolved && !neutral.coverage.faults);
        CHECK(introduced.coverage.hits == 1 && introduced.new_hits == (clearance > 0));
        CHECK(introduced.retained.at(0).record.pass &&
              introduced.retained.at(0).record.pass->miss_m < radius - 2.);
        CHECK(nominal.total == 6 && nominal.tested == 6 && !nominal.pruned);
    }
}

/// @brief Independent states on both sides of a jump take precedence over extrapolation.
void supplied_paths() {
    const std::array times{0., 2., 4., 6.};
    const States nominal{state(-2., 1.), std::nullopt, state(100.)};
    const States peer{state(0.), state(0.), state(0.)};
    const States first{state(20.), state(2., -2.), std::nullopt};
    const States second{std::nullopt, state(20.), state(0., 1.)};
    const std::array tracks{fleet::Track{2, peer}, fleet::Track{1, nominal}};
    const std::array variants{Variant{8, 3, {1, second}}, Variant{3, {}, {1, first}}};
    const fleet::Plan plan{times, tracks, screen::Sphere{.25}, 1};
    const auto study =
        rescreen::scan_split(plan, variants, std::array{5., 3., 1., 2., 0., 6.}).value();
    CHECK(study.edges_s == std::vector<double>({0., 1., 2., 3., 4., 5., 6.}));
    CHECK(study.nominal.coverage.hits == 1 && study.nominal.coverage.missing == 2);
    CHECK(study.nominal.candidates.at(0).slab == 1);
    const auto& alternate = study.variants[0];
    CHECK(alternate.candidate_id == 3 && alternate.new_hits == 1);
    CHECK(alternate.coverage.missing == 2 && alternate.retained.at(2).record.slab == 4);
    const auto& candidate = study.variants[1];
    CHECK(candidate.coverage.missing == 2 && candidate.new_hits == 0);
    CHECK(candidate.coverage.hits == 2);
    CHECK(candidate.retained.at(0).change == Change::unknown_history);
    CHECK(candidate.retained.at(1).change == Change::unknown_history);
    CHECK(candidate.retained.at(0).record.pass->tca_s == 1.);
    CHECK(candidate.retained.at(1).record.pass->tca_s == 0.);
    CHECK(first[1]->velocity_mps[0] == -2. && second[2]->velocity_mps[0] == 1.);
    for (const auto cut : {-1., 7., std::numeric_limits<double>::quiet_NaN()}) {
        auto bad = rescreen::scan_split(plan, variants, std::array{cut});
        CHECK(!bad && bad.error() == rescreen::Failure{fleet::Error::invalid_grid});
    }
    const auto mode = std::fegetround();
    if (std::fesetround(FE_UPWARD) == 0) {
        CHECK(!rescreen::scan_split(plan, variants, std::array{1.}));
        CHECK(std::fesetround(mode) == 0);
    }
}

/// @brief Preserve split enclosures for rounded separations, uncertain durations and overflow.
void split_residuals() {
    const std::array times{-1., 0., 1.};
    std::array<std::optional<CartesianState>, 2> a{state(0.), state(-0x1p-54)};
    std::array<std::optional<CartesianState>, 2> b{state(2.), state(1.)};
    const std::array tracks{fleet::Track{1, a}, fleet::Track{2, b}};
    const fleet::Plan plan{times, tracks, screen::Sphere{1.}, 1};
    const std::array variants{Variant{1, {}, {1, a}}};
    const auto boundary = rescreen::scan_split(plan, variants, std::array{0.}).value();
    for (const auto& c : {boundary.nominal.coverage, boundary.variants[0].coverage}) {
        CHECK(c.total == 2 && c.outside == 1 && c.unresolved == 1 && !c.hits);
        CHECK(c.pruned + c.tested == c.total);
    }
    // Rounding 1 - 2^-54 to 1 can create a hit at the model endpoint.
    const std::array edges{0x1p-54, 1., 2.};
    const std::array<std::optional<CartesianState>, 2> near{state(1., -1.), state(2.)};
    const std::array shifted{fleet::Track{1, a}, fleet::Track{2, near}};
    for (const double split : {.5, 1.}) {
        const auto result = rescreen::scan_split({edges, shifted, screen::Sphere{0x1p-56}, 1},
                                                 variants, std::array{split})
                                .value();
        const auto& original = result.nominal.coverage;
        CHECK(original.outside == (split == .5 ? 2u : 1u) && !original.hits &&
              original.unresolved == 1);
        CHECK(result.variants.front().coverage.unresolved == 1);
        const auto& bracket = result.nominal.candidates.at(0).pass;
        CHECK(bracket && bracket->closest_window.begin_s == 0. &&
              bracket->closest_window.end_s > split);
    }
    a[1] = state(-std::numeric_limits<double>::max());
    b[1] = state(std::numeric_limits<double>::max());
    const auto overflow = rescreen::scan_split(plan, variants, std::array{0.}).value();
    const auto& variant = overflow.variants.front();
    CHECK(variant.coverage.faults == 1 && variant.coverage.outside == 1);
    CHECK(!variant.retained.empty() &&
          variant.retained.front().record.fault == screen::Error::arithmetic_range);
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
        const auto split =
            rescreen::scan_split(plan, {variants.begin(), variants.size()}, std::array{.5});
        CHECK(!split && split.error() == reason);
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
    translated_contacts();
    displaced_controls();
    supplied_paths();
    split_residuals();
    invalid_studies();
    return finish();
}
