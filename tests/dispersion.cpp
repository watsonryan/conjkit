/**
 * @file dispersion.cpp
 * @brief Verify impulse timing, free-drift responses and full secondary re-screening.
 * @author Watson
 */
#include <conjkit/dispersion.hpp>

#include "reporting/check.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::dispersion;
/// @brief Three independently supplied slab starts.
using Starts = std::array<std::optional<CartesianState>, 3>;

/// @brief Create a planar test state.
/// @param x X position in meters.
/// @param v X velocity in meters per second.
/// @return State with zero remaining components.
CartesianState state(double x, double v = 0) {
    return {{x, 0, 0}, {v, 0, 0}};
}

/// @brief Synthetic nominal fleet with two distant secondaries and one nearby primary neighbor.
struct Example {
    std::array<double, 4> edges{10., 20., 30., 40.}; ///< Common grid in seconds.
    Starts primary{state(0), state(0), state(0)};    ///< Unmodified primary trajectory.
    Starts old{state(0), state(0), state(0)};        ///< Nominal contact.
    Starts right{state(10), state(10), state(10)};   ///< New contact after positive displacement.
    Starts left{state(-10), state(-10), state(-10)}; ///< New contact after negative displacement.
    std::array<fleet::Track, 4> tracks{fleet::Track{9, right}, fleet::Track{2, primary},
                                       fleet::Track{8, old},
                                       fleet::Track{4, left}}; ///< Stable object order.
    std::array<Candidate, 1> burns{
        Candidate{7, {14., 23.}, 18., {1., 0, 0}}}; ///< One nominal impulse.
    std::array<Deviation, 3> variants{
        Deviation{12, 7, 14., {-2., 0, 0}}, Deviation{16, 7, 23., {1., 0, 0}},
        Deviation{15, 7, 20., {-1., 0, 0}}}; ///< Early, late and missed burns.

    /// @brief Get a view of this source fleet.
    /// @return Nominal plan focused on object 2 with a 0.25 meter radius.
    fleet::Plan plan() const { return {edges, tracks, screen::Sphere{.25}, 2}; }
};

/// @brief Compare every scenario to exhaustive screening of independently reconstructed states.
/// @param example Original stationary fleet and burn requests.
/// @param result Generated tracks and re-screen results.
void verify(const Example& example, const Study& result) {
    const auto& screen = result.comparison;
    CHECK(result.paths.size() == screen.variants.size());
    CHECK(screen.secondary_ids == std::vector<std::uint64_t>({4, 8, 9}));
    const auto n = screen.edges_s.size() - 1;
    for (std::size_t i = 0; i < result.paths.size(); ++i) {
        const auto& path = result.paths[i];
        const auto& scenario = screen.variants[i];
        CHECK(!path.failure && path.id == scenario.id &&
              path.candidate_id == scenario.candidate_id);
        CHECK(path.states.size() == n && scenario.coverage.total == 3 * n);
        CHECK(path.before && path.after);
        if (!path.before || !path.after) return;
        CHECK(path.before->position_m == Vec3{} && path.after->position_m == Vec3{});
        CHECK(path.before->velocity_mps == Vec3{} && path.after->velocity_mps == path.delta_v_mps);
        CHECK(path.edge > 0 && path.edge < n && screen.edges_s[path.edge] == path.ignition_s);
        std::vector<std::optional<CartesianState>> expected;
        for (std::size_t s = 0; s < n; ++s) {
            const double dt = screen.edges_s[s] - path.ignition_s;
            const double speed = dt < 0 ? 0. : path.delta_v_mps[0];
            expected.push_back(state(speed * dt, speed));
            CHECK(path.states[s] && path.states[s]->position_m == expected[s]->position_m);
            CHECK(path.states[s] && path.states[s]->velocity_mps == expected[s]->velocity_mps);
        }
        std::size_t retained = 0;
        for (const auto& other : example.tracks) {
            if (other.id == screen.protected_id) continue;
            const std::vector<std::optional<CartesianState>> constant(n, other.states[0]);
            const std::array tracks{fleet::Track{2, expected}, fleet::Track{other.id, constant}};
            std::vector<fleet::Record> direct(n);
            const auto page = fleet::scan({screen.edges_s, tracks, screen.volume, 2}, 0, direct);
            CHECK(page && page->used == n);
            for (const auto& row : direct) {
                if (row.status == fleet::Status::outside) continue;
                ++retained;
                auto found = std::ranges::find_if(scenario.retained, [&](const auto& current) {
                    return current.record.secondary == row.secondary &&
                           current.record.slab == row.slab;
                });
                CHECK(found != scenario.retained.end());
                if (found == scenario.retained.end()) continue;
                CHECK(found->record.status == row.status);
                CHECK(found->record.pass && found->record.pass->tca_s == row.pass->tca_s);
                CHECK(found->record.pass && found->record.pass->miss_m == row.pass->miss_m);
            }
        }
        CHECK(scenario.retained.size() == retained);
    }
}

/// @brief Split every time window and test candidate, timing errors, reversal and missed impulse.
void model() {
    Example e;
    auto result = dispersion::scan(e.plan(), e.burns, e.variants);
    CHECK(result);
    if (!result) return;
    const auto& comparison = result->comparison;
    CHECK(comparison.edges_s == std::vector<double>({10, 14, 18, 20, 23, 30, 40}));
    CHECK(result->source_slabs == std::vector<std::size_t>({0, 0, 0, 1, 1, 2}));
    CHECK(result->original_nominal.coverage.total == 9);
    CHECK(comparison.nominal.coverage.total == 18);
    CHECK(result->paths.size() == 4);
    if (result->paths.size() != 4) return;
    verify(e, *result);
    CHECK(result->paths[0].id == 7 && result->paths[0].ignition_s == 18.);
    CHECK(result->paths[1].delta_v_mps[0] == -1.);
    CHECK(result->paths[2].delta_v_mps[0] == 2.);
    CHECK(result->paths[3].delta_v_mps == Vec3{});
    for (int i = 0; i < 3; ++i) {
        const auto& scenario = comparison.variants[i];
        CHECK(scenario.new_hits == 1);
        const auto hit = std::ranges::find(scenario.retained, rescreen::Change::introduced_hit,
                                           &rescreen::Row::change);
        CHECK(hit != scenario.retained.end());
        if (hit != scenario.retained.end()) {
            CHECK(hit->record.secondary == (i == 1 ? 4u : 9u));
            const double t = comparison.edges_s[hit->record.slab] + hit->record.pass->tca_s;
            CHECK(t == (i == 1 ? 24. : 28.));
        }
    }
    CHECK(comparison.variants[3].new_hits == 0);
    CHECK(e.primary[2]->position_m == Vec3{} && e.primary[2]->velocity_mps == Vec3{});
    std::ranges::reverse(e.variants);
    auto shuffled = dispersion::scan(e.plan(), e.burns, e.variants);
    CHECK(shuffled && shuffled->comparison.edges_s == comparison.edges_s);
    if (shuffled) verify(e, *shuffled);
}

/// @brief Respect source discontinuities on both sides of a burn and transmit all components.
void discontinuities() {
    Example e;
    e.primary = {state(2, 3), state(100, -1), state(20, 2)};
    e.right = {state(20, -1), state(12, 1), state(4)};
    const std::array candidates{Candidate{1, {20, 20}, 20, {1, 2, 3}},
                                Candidate{2, {15, 35}, 25, {-1, -2, -3}}};
    auto result = dispersion::scan(e.plan(), candidates, {}).value();
    CHECK(result.paths.size() == 2);
    CHECK(result.comparison.edges_s == std::vector<double>({10, 15, 20, 25, 30, 35, 40}));
    const auto& exact = result.paths[0];
    CHECK(exact.before && exact.before->position_m == Vec3{32, 0, 0});
    CHECK(exact.before && exact.before->velocity_mps == Vec3{3, 0, 0});
    CHECK(exact.after && exact.after->position_m == Vec3{100, 0, 0});
    CHECK(exact.after && exact.after->velocity_mps == Vec3{0, 2, 3});
    CHECK(exact.states[3]->position_m == Vec3{100, 10, 15});
    CHECK(exact.states[4]->position_m == Vec3{30, 20, 30});
    CHECK(exact.states[5]->position_m == Vec3{45, 30, 45});
    CHECK(result.paths[1].before->position_m == Vec3{95, 0, 0});
    CHECK(result.paths[1].after->velocity_mps == Vec3{-2, -2, -3});
    CHECK(result.paths[1].states[4]->position_m == Vec3{15, -10, -15});
    // Moving secondary hits the unsplit primary between the inserted start and ignition.
    CHECK(result.original_nominal.coverage.hits >= 1);
    CHECK(result.comparison.nominal.coverage.hits >= 1);
}

/// @brief Propagation through lost primary observations is unavailable until a new study.
void interruptions() {
    Example e;
    e.primary[1].reset();
    e.left[0].reset();
    auto study = dispersion::scan(e.plan(), e.burns, e.variants).value();
    const auto& path = study.paths[0];
    CHECK(path.failure && path.failure->slab == 3 && path.failure->reason == Break::missing_state);
    CHECK(path.after && path.before && !path.states[3] && !path.states.back());
    CHECK(!study.paths[2].after && !study.paths[2].before);
    CHECK(study.comparison.variants[0].coverage.missing == 12);
    CHECK(study.comparison.nominal.coverage.missing == 9);
    CHECK(study.comparison.variants[0].coverage.hits > 0);
    e.primary[1] = state(std::numeric_limits<double>::quiet_NaN());
    auto broken = dispersion::scan(e.plan(), e.burns, e.variants).value();
    CHECK(broken.paths[0].failure->reason == Break::invalid_state);
    CHECK(broken.comparison.nominal.coverage.faults == 6);
    CHECK(!broken.paths[0].states.back());
    e.primary[1] = state(0);
    e.primary[0].reset();
    auto recovered = dispersion::scan(e.plan(), e.burns, e.variants).value();
    CHECK(!recovered.paths[2].failure && recovered.paths[2].after);
    CHECK(recovered.paths[3].failure && !recovered.paths[3].before && !recovered.paths[3].after);
    e.primary[0] = state(0);
    e.burns[0].delta_v_mps[0] = std::numeric_limits<double>::max();
    auto overflow = dispersion::scan(e.plan(), e.burns, {}).value();
    CHECK(overflow.paths[0].failure &&
          overflow.paths[0].failure->reason == Break::arithmetic_range);
    CHECK(!overflow.paths[0].states.back() && overflow.comparison.variants[0].coverage.missing > 0);
}

/// @brief Exercise the exact crossing under spatial translations, epoch shifts and extra splits.
void translated_contacts() {
    constexpr double ulp = 0x1p-30, radius = 1000.;
    const std::array<screen::Volume, 3> volumes{screen::Sphere{radius},
                                                screen::Box{{radius, radius, radius}},
                                                screen::Ellipsoid{{radius, radius, radius}}};
    for (double origin : {0., 7'000'000., -7'000'000.})
        for (double epoch : {0., 0x1p32, -0x1p32})
            for (double impulse : {0., 0x1p-10})
                for (bool refine : {false, true}) {
                    const std::array times{epoch, epoch + 4.};
                    const std::array<std::optional<CartesianState>, 1> a{
                        CartesianState{{0., origin, 0.}, {-7500., 3 * ulp / 8, 0.}}};
                    const std::array<std::optional<CartesianState>, 1> b{CartesianState{
                        {-30000., origin + radius + impulse + ulp, 0.}, {7500., -3 * ulp / 8, 0.}}};
                    const std::array tracks{fleet::Track{2, b}, fleet::Track{1, a}};
                    const auto start = epoch + (refine ? .5 : 1.);
                    const auto end = epoch + (refine ? 2.5 : 1.);
                    const std::array burns{
                        Candidate{3, {start, end}, epoch + 1., {0., impulse, 0.}}};
                    for (const auto& volume : volumes) {
                        auto study = dispersion::scan({times, tracks, volume, 1}, burns, {});
                        CHECK(study);
                        if (!study) continue;
                        const auto& nominal = study->comparison.nominal;
                        const auto& scenario = study->comparison.variants.front();
                        CHECK(nominal.coverage.hits == (impulse == 0.));
                        CHECK(scenario.coverage.hits == 1);
                        CHECK(scenario.new_hits == (impulse != 0.));
                        CHECK(scenario.coverage.total == scenario.coverage.outside + 1);
                        CHECK(scenario.retained.size() == 1);
                        if (scenario.retained.empty()) continue;
                        const auto& hit = scenario.retained.front().record;
                        CHECK(hit.slab == study->paths.front().edge);
                        CHECK(hit.pass && hit.pass->contact == screen::Contact::intersects);
                        // At epoch+2 the exact relative components are (0, radius-ulp/2, 0).
                        CHECK(hit.pass && hit.pass->miss_m <= radius - ulp / 2);
                        CHECK(hit.pass && hit.pass->window && hit.pass->window->begin_s <= 1. &&
                              hit.pass->window->end_s >= 1.);
                    }
                }
}

/// @brief Compare split and original inventories with a full meter of clearance or penetration.
void displaced_controls() {
    constexpr double u = 0x1p-30, radius = 1000., altitude = 7'000'000.;
    const std::array times{0., 4.};
    const std::array<std::optional<CartesianState>, 1> a{
        CartesianState{{0., altitude, 0.}, {-7500., 3 * u / 8, 0.}}};
    for (double clearance : {-1., 1.}) {
        const std::array<std::optional<CartesianState>, 1> b{CartesianState{
            {-30000., altitude + radius + u + clearance, 0.}, {7500., -3 * u / 8, 0.}}};
        const std::array tracks{fleet::Track{1, a}, fleet::Track{2, b}};
        // A zero burn leaves the split nominal unchanged. A 4 m/s increment over
        // one second introduces a well-resolved hit from the outside control.
        const std::array candidates{Candidate{3, {.5, 2.5}, 1., {}},
                                    Candidate{4, {.25, 3.}, 1., {0., 4., 0.}}};
        const auto result =
            dispersion::scan({times, tracks, screen::Sphere{radius}, 1}, candidates, {}).value();
        const auto& nominal = result.comparison.nominal.coverage;
        const auto& neutral = result.comparison.variants.at(0);
        const auto& introduced = result.comparison.variants.at(1);
        CHECK(result.original_nominal.coverage.hits == (clearance < 0));
        CHECK(nominal.hits == (clearance < 0) && !nominal.missing && !nominal.faults &&
              !nominal.unresolved);
        CHECK(neutral.coverage.hits == nominal.hits && neutral.coverage.outside == nominal.outside);
        CHECK(!neutral.new_hits && !neutral.coverage.unresolved && !neutral.coverage.faults);
        CHECK(introduced.coverage.hits == 1 && introduced.new_hits == (clearance > 0));
        CHECK(introduced.retained.at(0).record.pass &&
              introduced.retained.at(0).record.pass->miss_m < radius - 2.);
        CHECK(result.source_slabs.size() == 6 &&
              std::ranges::all_of(result.source_slabs, [](auto source) { return source == 0; }));
    }
}

/// @brief Retain uncertain boundary arithmetic and account for a lost velocity increment.
void residuals() {
    const std::array times{-1., 0., 1.};
    std::array<std::optional<CartesianState>, 2> a{state(0.), state(0.)};
    std::array<std::optional<CartesianState>, 2> b{state(2.), state(1.5, 0x1p53)};
    const std::array tracks{fleet::Track{1, a}, fleet::Track{2, b}};
    const fleet::Plan plan{times, tracks, screen::Sphere{1.}, 1};
    std::array candidates{Candidate{1, {0., 0.}, 0., {0x1p53, 0., 0.}}};
    const std::array errors{Deviation{2, 1, 0., {1., 0., 0.}}};
    const auto velocity = dispersion::scan(plan, candidates, errors).value();
    CHECK(velocity.paths[1].delta_v_residual_mps == Vec3{1., 0., 0.});
    CHECK(velocity.comparison.variants[0].coverage.outside == 2);
    CHECK(velocity.comparison.variants[1].coverage.hits == 1);
    CHECK(velocity.comparison.variants[1].new_hits == 1);

    candidates[0].delta_v_mps = {};
    a[1] = state(-0x1p-54);
    b[1] = state(1.);
    const auto boundary = dispersion::scan(plan, candidates, {}).value();
    for (const auto& c :
         {boundary.comparison.nominal.coverage, boundary.comparison.variants[0].coverage}) {
        CHECK(c.total == 2 && c.outside == 1 && c.unresolved == 1 && !c.hits);
        CHECK(c.pruned + c.tested == c.total);
    }
    // Duration rounding makes the last representable point coincide with
    // the model threshold. Require retention across the inserted edge.
    const std::array shifted{0x1p-54, 1.};
    const std::array<std::optional<CartesianState>, 1> near{state(1., -1.)};
    const std::array shifted_tracks{fleet::Track{1, std::span{a}.first(1)}, fleet::Track{2, near}};
    const std::array zero{Candidate{3, {.5, .5}, .5, {}}};
    const auto clock =
        dispersion::scan({shifted, shifted_tracks, screen::Sphere{0x1p-56}, 1}, zero, {}).value();
    const auto& last = clock.comparison.variants.front();
    CHECK(last.coverage.outside == 1 && last.coverage.unresolved == 1);
    CHECK(last.coverage.unresolved == clock.comparison.nominal.coverage.unresolved);
    // No drift at the start of the original interval. Only the loss in
    // 1 - 2^-54 can create the apparent hit at the rounded endpoint.
    const std::array edges{0x1p-54, 1., 2.};
    const std::array<std::optional<CartesianState>, 2> exact_duration{state(1., -1.), state(2.)};
    const std::array exact_tracks{fleet::Track{1, a}, fleet::Track{2, exact_duration}};
    const std::array at_edge{Candidate{3, {1., 1.}, 1., {}}};
    const auto duration =
        dispersion::scan({edges, exact_tracks, screen::Sphere{0x1p-56}, 1}, at_edge, {}).value();
    const auto& original = duration.comparison.nominal.coverage;
    CHECK(original.outside == 1 && !original.hits && original.unresolved == 1);
    CHECK(duration.comparison.variants.front().coverage.unresolved == 1);

    const auto& bracket = duration.comparison.nominal.candidates.at(0).pass;
    CHECK(bracket && bracket->closest_window.begin_s == 0. && bracket->closest_window.end_s > 1.);

    a[1] = state(-std::numeric_limits<double>::max());
    b[1] = state(std::numeric_limits<double>::max());
    const auto overflow = dispersion::scan(plan, candidates, {}).value();
    const auto& variant = overflow.comparison.variants.front();
    CHECK(variant.coverage.faults == 1 && variant.coverage.outside == 1);
    CHECK(!variant.retained.empty() &&
          variant.retained.front().record.fault == screen::Error::arithmetic_range);
}

/// @brief Reject structural inconsistencies before exposing a partial study.
void invalid() {
    Example e;
    const auto plan = e.plan();
    const auto bad = std::numeric_limits<double>::quiet_NaN();
    CHECK(!dispersion::scan(plan, {}, {}));
    auto input = e.burns;
    for (const auto candidate :
         std::array{Candidate{0, {11, 20}, 15, {}}, Candidate{7, {14, 13}, 14, {}},
                    Candidate{7, {9, 22}, 14, {}}, Candidate{7, {14, 41}, 20, {}},
                    Candidate{7, {10, 21}, 10, {}}, Candidate{7, {20, 40}, 40, {}},
                    Candidate{7, {14, 19}, bad, {}}, Candidate{7, {14, 19}, 15, {0, bad, 0}},
                    Candidate{7, {14, 19}, 20, {}}, Candidate{7, {14, bad}, 15, {}}}) {
        input[0] = candidate;
        CHECK(!dispersion::scan(plan, input, {}));
    }
    const std::array duplicate{e.burns[0], e.burns[0]};
    CHECK(!dispersion::scan(plan, duplicate, {}));
    for (const auto deviation :
         std::array{Deviation{0, 7, 15, {}}, Deviation{7, 7, 15, {}}, Deviation{1, 8, 15, {}},
                    Deviation{1, 7, 24, {}}, Deviation{1, 7, 15, {0, 0, bad}}}) {
        const std::array variants{deviation};
        CHECK(!dispersion::scan(plan, e.burns, variants));
    }
    auto wrong = plan;
    wrong.protected_id.reset();
    CHECK(!dispersion::scan(wrong, e.burns, {}));
    wrong.protected_id = 42;
    CHECK(!dispersion::scan(wrong, e.burns, {}));
    const int mode = std::fegetround();
    if (std::fesetround(FE_UPWARD) == 0) {
        CHECK(!dispersion::scan(plan, e.burns, {}));
        CHECK(std::fesetround(mode) == 0);
    }
}
} // namespace

/// @brief Run synthetic free-drift and dispersion coverage checks.
/// @return Zero when all checks pass.
int main() {
    model();
    discontinuities();
    interruptions();
    translated_contacts();
    displaced_controls();
    residuals();
    invalid();
    return finish();
}
