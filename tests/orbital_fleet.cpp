/**
 * @file orbital_fleet.cpp
 * @brief Check bounded catalog screening against circular orbits and analytic polynomial controls.
 * @author Watson
 */
#include <conjkit/orbital_fleet.hpp>
#include "orbital_controls.hpp"

#include <cfenv>
#include <limits>

namespace {
using namespace orbital_test;
using namespace conjkit::orbital_fleet;
using screen::Occupancy;

/// @brief Per-slab geometric refinement policy.
constexpr screen::RefinementOptions options{1e-4, 40, 8191};
/// @brief Centered unit sphere.
const schedule::Sweep unit{screen::Sphere{1}, screen::Sphere{1}};

/// @brief Test candidate membership at an exact fixture time in seconds.
/// @param study Ordered pair analysis.
/// @param time SI seconds relative to the start of the analytic fixture.
/// @param require_confirmation Require a confirmed visit spanning this time.
/// @return True when the analytic time remains inside a retained interval.
bool retained(const schedule::Study& study, double time, bool require_confirmation = true) {
    auto at_fraction = [&](std::size_t s, double fraction) {
        const auto first = study.boundaries.at(s).time.tai_ns;
        const auto last = study.boundaries.at(s + 1).time.tai_ns;
        return (double(first - at(0s).tai_ns) + fraction * double(last - first)) * 1e-9;
    };
    for (const auto& visit : study.visits) {
        const auto& left = study.cells.at(visit.first_cell);
        const auto& right = study.cells.at(visit.end_cell - 1);
        if ((!require_confirmation || visit.confirmed) &&
            at_fraction(left.slab, left.begin_fraction) <= time &&
            time <= at_fraction(right.slab, right.end_fraction))
            return true;
    }
    return false;
}

/// @brief Check all role permutations against the independent closed circular range function.
void kepler() {
    constexpr double radius = 7'278'000.;
    const double n = std::sqrt(3.986004418e14 / (radius * radius * radius));
    const double half_width = std::asin(1000. / (2. * radius)) / n;
    CHECK(std::abs(half_width - .06756272264080703) < 1e-15);
    for (const auto& [step, phase] : {std::pair{120, 119.9}, {80, 120.2}, {60, 120.}, {120, 145.3}})
        for (bool reverse : {false, true}) {
            const auto ledger = orbit(step, phase, reverse);
            const auto slabs = ledger.edges().size() - 1;
            std::vector<std::optional<schedule::Sweep>> volumes(
                slabs, schedule::Sweep{screen::Sphere{1000}, screen::Sphere{1000}});
            for (auto focus : {0u, 10u, 20u}) {
                Plan plan{ledger, volumes, volume_id, options};
                if (focus) plan.protected_id = focus;
                for (auto mode : {Mode::exhaustive, Mode::indexed}) {
                    const auto study = scan(plan, mode).value();
                    const auto& count = study.coverage;
                    CHECK(study.ledger == ledger.identity() && study.volume_profile == volume_id);
                    CHECK(study.classified() && study.pairs.size() == (focus ? 2 : 3));
                    CHECK(count.total == slabs * study.pairs.size());
                    CHECK(!count.missing && !count.faults && !count.unresolved);
                    CHECK(count.hits == (phase == 120. ? 2 : 1));
                    CHECK(count.total == count.tested + count.pruned &&
                          count.total == count.outside + count.hits);
                    CHECK(mode == Mode::exhaustive ? !count.pruned : count.pruned >= slabs);
                    for (const auto& pair : study.pairs) {
                        const auto& detail = pair.detail;
                        CHECK(!focus || pair.primary == focus);
                        CHECK(!detail.unavailable && detail.slabs.size() == slabs);
                        CHECK(detail.boundaries.size() == ledger.edges().size());
                        const bool translated = pair.primary == 30 || pair.secondary == 30;
                        if (translated) {
                            CHECK(detail.visits.empty() && !detail.retain_at_tca());
                        } else {
                            CHECK(detail.visits.size() == 1 && detail.retain_at_tca());
                            CHECK(retained(detail, phase - half_width));
                            CHECK(retained(detail, phase));
                            CHECK(retained(detail, phase + half_width));
                        }
                        for (const auto& slab : detail.slabs) {
                            if (mode == Mode::indexed && translated) CHECK(slab.exclusion);
                            if (!slab.exclusion) continue;
                            const auto& proof = *slab.exclusion;
                            CHECK(mode == Mode::indexed && proof.margin_m > 0 && proof.axis < 3);
                            CHECK(proof.radius_m >= 1000. && proof.position_error_m > 0.);
                            CHECK(proof.margin_m <= proof.lower_m - proof.radius_m);
                            CHECK(slab.nodes == 0 && slab.count == 1);
                            const auto& cell = detail.cells.at(slab.first_cell);
                            CHECK(cell.occupancy == Occupancy::outside &&
                                  cell.stop == schedule::Stop::excluded);
                        }
                    }
                }
            }
        }
}

/// @brief Run one primary and one secondary over a single six-second slab.
/// @param ledger Shared, normalized pair.
/// @param volume Profile over the closed interval or missing.
/// @param budget Work controls.
/// @param mode Compare indexed and exhaustive calculations.
/// @return Complete single-pair study.
Study single(const trajectory::Ledger& ledger, std::optional<schedule::Sweep> volume = unit,
             screen::RefinementOptions budget = options, Mode mode = Mode::indexed) {
    std::array shapes{volume};
    return scan({ledger, shapes, volume_id, budget}, mode).value();
}

/// @brief Check tangency, two minima, endpoint contact and a penetration away from TCA.
void analytic() {
    const auto base = polynomial("A", zero);
    const auto two = polynomial(
        "B", [](double t) { return io::State{{(t - 1.) * (t - 5.), 0, 0}, {2. * t - 6., 0, 0}}; });
    const auto tangent =
        polynomial("B", [](double t) { return io::State{{t - 3., 1., 0}, {1., 0, 0}}; });
    const auto endpoint =
        polynomial("B", [](double t) { return io::State{{7. - t, 0, 0}, {-1., 0, 0}}; });
    const auto off =
        polynomial("B", [](double t) { return io::State{{t - 3., t + 2., 0}, {1., 1., 0}}; });
    for (auto mode : {Mode::indexed, Mode::exhaustive}) {
        const auto a = single(pair(base, two), unit, options, mode).pairs.at(0).detail;
        CHECK(a.visits.size() == 2 && retained(a, 1.) && retained(a, 5.) &&
              !retained(a, 3., false));
        const auto b = single(pair(base, tangent), unit, options, mode).pairs.at(0).detail;
        CHECK(retained(b, 3., false) && !retained(b, 2.99, false));
        const auto c = single(pair(base, endpoint), unit, options, mode).pairs.at(0).detail;
        CHECK(retained(c, 6., false) && c.boundaries.back().owner == 0);
        const auto axes = screen::Ellipsoid{{.35, 8., 1.}};
        const auto d =
            single(pair(base, off), schedule::Sweep{axes, axes}, options, mode).pairs.at(0).detail;
        // t=0.5 minimizes range. Only the later passage near t=3 enters the ellipsoid.
        CHECK(retained(d, 3.) && !retained(d, .5, false) && !d.retain_at_tca());
    }
    const auto missing = single(pair(base, two, schedule::ErrorBounds{1e-5, {}}));
    CHECK(missing.coverage.hits == 1 && missing.pairs.at(0).detail.uncertain_trend > 0);
    const auto limited = single(pair(base, two), unit, {1e-9, 0, 1});
    CHECK(!limited.classified() && limited.coverage.unresolved == 1);
    CHECK(limited.pairs.at(0).detail.limited && retained(limited.pairs.at(0).detail, 1., false));
}

/// @brief Distinguish mathematical ambiguity from missing evidence and stopped work.
void minimum_controls() {
    const auto origin_body = polynomial("A", zero);
    const auto twin = polynomial("B", [](double t) {
        return io::State{{(t - 1.) * (t - 5.), 0., 0.}, {2. * t - 6., 0., 0.}};
    });
    const auto flat = pair(origin_body, polynomial("B", zero));
    const auto both = pair(origin_body, twin);
    const auto absent = pair(origin_body, twin, {});
    const auto tangent = [&](double miss) {
        return pair(origin_body, polynomial("B", [&](double t) {
                        return io::State{{t - 3., miss, 0.}, {1., 0., 0.}};
                    }));
    };
    const auto linear = [&](bool forward) {
        return pair(origin_body, polynomial("B", [&](double t) {
                        return io::State{{.125 + (forward ? t : 6. - t), 0., 0.},
                                         {forward ? 1. : -1., 0., 0.}};
                    }));
    };
    for (auto mode : {Mode::indexed, Mode::exhaustive}) {
        auto reject = [&](const trajectory::Ledger& ledger, MinimumIssue reason,
                          schedule::Sweep shape = unit,
                          screen::RefinementOptions controls = options) {
            const auto study = single(ledger, shape, controls, mode);
            const auto diagnostic = diagnose_minimum(study.pairs.front(), ledger);
            CHECK(!diagnostic && diagnostic.error() == reason);
            CHECK(!minimum(study.pairs.front(), ledger));
        };
        reject(tangent(1.), MinimumIssue::unconfirmed);
        reject(tangent(1. + 1.e-8), MinimumIssue::no_visit);
        reject(flat, MinimumIssue::plateau);
        reject(absent, MinimumIssue::missing_coverage);
        reject(both, MinimumIssue::multiple_visits);
        reject(both, MinimumIssue::competing_extrema, {screen::Sphere{5.}, screen::Sphere{5.}});
        reject(both, MinimumIssue::work_limit, unit, {1.e-12, 0, 1});
        const auto split = single(both, unit, options, mode);
        for (std::size_t i = 0; i < 2; ++i) {
            const auto tca = diagnose_minimum(split.pairs.front(), both, i);
            const auto truth = at(i ? 5s : 1s);
            CHECK(tca && tca->earliest() <= truth && truth <= tca->latest());
        }
        for (bool forward : {false, true}) {
            const auto ledger = linear(forward);
            const auto study = single(ledger, unit, options, mode);
            const auto tca = diagnose_minimum(study.pairs.front(), ledger);
            CHECK(tca && tca->earliest() == at(forward ? 0s : 6s) &&
                  tca->earliest() == tca->latest());
        }
        const std::array impulses{at(3s)};
        const std::array shapes{std::optional{unit}, std::optional{unit}};
        for (double miss : {.0625, 0.}) {
            auto left = [&](double t) { return io::State{{3. - t + miss, 0., 0.}, {-1., 0., 0.}}; };
            auto right = [&](double t) { return io::State{{t - 3. + miss, 0., 0.}, {1., 0., 0.}}; };
            const auto a = product("A", {block(0, 3, 3, left), block(3, 6, 3, right)});
            const auto ledger = pair(a, polynomial("B", zero), exact, impulses);
            for (auto primary : {10u, 20u}) {
                auto result = scan({ledger, shapes, volume_id, options, primary}, mode).value();
                const auto& p = result.pairs.front();
                CHECK(p.detail.boundaries[1].impulse && p.detail.boundaries[1].owner == 0);
                for (bool local : {false, true}) {
                    const auto tca =
                        minimum(p, ledger, local ? std::optional<std::size_t>{0} : std::nullopt);
                    CHECK(tca && tca->earliest() == at(3s) && tca->latest() == at(3s));
                }
            }
        }
    }
}

/// @brief Enclose moving axes, uncertain dimensions, rotation and inflated position errors.
void moving() {
    const auto base = polynomial("A", zero);
    const auto other = polynomial("B", [](double) { return io::State{{3., 0, 0}, {}}; });
    const auto ledger = pair(base, other);
    for (bool box : {false, true}) {
        auto volume = [&](double a) -> screen::Volume {
            if (box) return screen::Box{{.5, a, .5}};
            return screen::Ellipsoid{{.5, a, .5}};
        };
        const schedule::Sweep moving_axes{volume(3.),   volume(5.), {1, 0, 0, 0},
                                          {0, 0, 0, 1}, .05,        .01};
        const auto result = single(ledger, moving_axes);
        CHECK(result.coverage.hits == 1 && !result.coverage.pruned);
        CHECK(retained(result.pairs.at(0).detail, 3.));
    }
    const auto near = polynomial("B", [](double) { return io::State{{1.05, 0, 0}, {}}; });
    auto inflated = unit;
    inflated.dimension_error_m = .1;
    const auto dimension = single(pair(base, near), inflated);
    CHECK(!dimension.coverage.pruned && dimension.coverage.unresolved == 1);
    const auto state = single(pair(base, near, schedule::ErrorBounds{.1, .1}));
    CHECK(!state.coverage.pruned && state.coverage.unresolved == 1);
    const auto corner = polynomial("B", [](double) { return io::State{{1.3, 0, 0}, {}}; });
    const screen::Box box{{1., 1., 1.}};
    const schedule::Sweep tilted{
        box, box, {1, 0, 0, .414213562373095}, {1, 0, 0, .414213562373095}};
    CHECK(single(pair(base, corner), tilted).coverage.hits == 1);
}

/// @brief Keep gaps, invalid sweeps, uncovered errors and invalid work requests explicit.
void unavailable() {
    const auto base = polynomial("A", zero);
    const auto far = polynomial("B", [](double) { return io::State{{5000., 0., 0.}, {}}; });
    const auto ledger = pair(base, far);
    const auto gap = single(pair(base, far, {}));
    CHECK(!gap.classified() && gap.coverage.missing == 1 && !gap.coverage.pruned);
    CHECK(gap.pairs.at(0).detail.slabs.at(0).status == schedule::Status::missing_motion);
    CHECK(single(ledger, std::nullopt).coverage.missing == 1);
    auto invalid = unit;
    invalid.end_frame = {-1, 0, 0, 0};
    CHECK(single(ledger, invalid).coverage.faults == 1);
    invalid = unit;
    invalid.dimension_error_m = std::numeric_limits<double>::quiet_NaN();
    CHECK(single(ledger, invalid).coverage.faults == 1);
    const auto broken = product("A", {block(0, 2, 2, zero), block(4, 6, 2, zero)});
    const auto missing = pair(broken, far);
    std::array<std::optional<schedule::Sweep>, 3> shapes{unit, unit, unit};
    const auto partial = scan({missing, shapes, volume_id, options}).value();
    CHECK(partial.coverage.missing == 1 && partial.coverage.pruned == 2 && !partial.classified());
    CHECK(partial.pairs.at(0).detail.slabs.at(1).status == schedule::Status::missing_motion);
    CHECK(!scan({ledger, shapes, volume_id, options}));
    const std::array profile{std::optional{unit}};
    CHECK(!scan({ledger, profile, {}, options}));
    CHECK(!scan({ledger, profile, volume_id, {}}));
    CHECK(!scan({ledger, profile, volume_id, options, 40}));
    CHECK(!scan({ledger, profile, volume_id, options}, static_cast<Mode>(255)));
    if (std::fesetround(FE_DOWNWARD) == 0) {
        CHECK(!scan({ledger, profile, volume_id, options}));
        CHECK(std::fesetround(FE_TONEAREST) == 0);
    }
}
} // namespace

/// @brief Verify orbital and polynomial controls, inclusion, pruning and coverage failures.
/// @return Zero when all bounded fleet assertions pass.
int main() {
    kepler();
    analytic();
    minimum_controls();
    moving();
    unavailable();
    return finish();
}
