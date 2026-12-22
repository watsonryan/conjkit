/**
 * @file sdmc.cpp
 * @brief Check continuous orbital and linear contacts, joint draws and frozen binomial studies.
 * @author Watson
 */
#include "reporting/check.hpp"
#include "sdmc_cases.hpp"
#include <conjkit/sdmc.hpp>
#include <cmath>
#include <limits>
#include <numbers>

namespace {
using namespace conjkit;
using namespace conjkit::sdmc;
/// @brief Opposing circular orbits passing through the same point at time t.
/// @param t Crossing epoch in seconds.
/// @return A unit-radius pair with opposite angular velocities.
Pair crossing(double t) {
    const double c = std::cos(t), s = std::sin(t);
    return {CartesianState{{c, -s, 0}, {s, c, 0}}, CartesianState{{c, s, 0}, {s, -c, 0}}};
}

/// @brief Check constrained closest approach, first entry, grazing, and zero relative speed.
void linear() {
    Pair pair{CartesianState{}, CartesianState{{-4., .6, 0}, {2., 0, 0}}};
    Window w{1., 0., 4., 1., 0., 256};
    const auto result = evaluate(pair, w, Dynamics::rectilinear);
    CHECK(result && result->entry_s && std::abs(*result->entry_s - 1.6) < 1e-14);
    CHECK(result && result->closest_s == 2. && result->distance_m == .6);
    w.end_s = 1.;
    const auto clipped = evaluate(pair, w, Dynamics::rectilinear);
    CHECK(clipped && !clipped->entry_s && clipped->closest_s == 1.);
    w.end_s = 4.;
    pair[1].position_m[1] = 1.;
    const auto tangent = evaluate(pair, w, Dynamics::rectilinear);
    CHECK(tangent && tangent->entry_s == 2.);
    w.guard_m = 1e-6;
    CHECK(evaluate(pair, w, Dynamics::rectilinear) == std::unexpected(Error::unresolved_contact));
    pair[1] = pair[0];
    const auto stationary = evaluate(pair, w, Dynamics::rectilinear);
    CHECK(stationary && stationary->entry_s == 0. && stationary->initial_overlap);
    w.begin_s = 4.;
    CHECK(evaluate(pair, w, Dynamics::rectilinear)->entry_s == 4.);
}

/// @brief Two-body unit circles have distance 2 |sin(t - 0.37)| for both solvers.
void orbital() {
    constexpr double pi = std::numbers::pi;
    const auto pair = crossing(.37);
    Window window{1., 0., 2 * pi, .01, 0., 2048};
    for (auto mode : {Dynamics::two_body, Dynamics::alternate}) {
        const auto result = evaluate(pair, window, mode, 1e-11);
        CHECK(result && result->entry_s &&
              std::abs(*result->entry_s - (.37 - std::asin(.005))) < 2e-11);
        CHECK(result && result->distance_m < 2e-11 && result->contacts == 2);
        Study plan{{pair, {}, window, 84, 10, .95}, mode};
        plan.options.bins = 4;
        const auto estimate = run(plan);
        CHECK(estimate && estimate->counts.hits == 10 && estimate->statistics.contacts == 20);
        CHECK(estimate && estimate->statistics.first[0] == 10 &&
              estimate->statistics.first[2] == 0);
        CHECK(estimate && estimate->statistics.all[2] == 10 && estimate->statistics.all[0] == 10);
        CHECK(estimate && estimate->probability == 1 && estimate->limits.upper == 1);
        CHECK(estimate && std::abs(estimate->central.lower - std::pow(.025, .1)) < 1e-13);
        plan.ensemble.window.max_intervals = 1;
        const auto limited = run(plan);
        CHECK(!limited && limited.error().trial == 0);
    }
    window.end_s = .3;
    CHECK(!evaluate(pair, window, Dynamics::two_body)->entry_s);
    window.begin_s = window.end_s = .37;
    CHECK(evaluate(pair, window, Dynamics::two_body)->initial_overlap);
    window.begin_s = .4;
    CHECK(!evaluate(pair, window, Dynamics::two_body));
}

/// @brief Compare a projected isotropic normal to its exact Rayleigh disk probability.
void distribution() {
    Study plan{{{CartesianState{}, CartesianState{{-4., 0, 0}, {2., 0, 0}}},
                {},
                {1., 0., 4., 1., 0., 256},
                77123,
                65536,
                .95},
               Dynamics::position_only};
    auto& factor = plan.ensemble.factor;
    factor[7][1] = factor[8][2] = 1.;
    factor[10][3] = 1.;
    factor[6][0] = factor[0][0] = 4.;
    auto outcome = run(plan);
    const double exact = -std::expm1(-.5);
    CHECK(outcome &&
          std::abs(outcome->probability - exact) < 5 * std::sqrt(exact * (1 - exact) / 65536));
    CHECK(outcome && outcome->statistics.first[0] == outcome->counts.hits);
    CHECK(outcome && outcome->statistics.earliest_s &&
          *outcome->statistics.earliest_s >= 1.5 - 1e-14);
    CHECK(outcome && outcome->statistics.latest_s && *outcome->statistics.latest_s <= 2.);
    const auto fixed = trial(plan, 31);
    CHECK(fixed && fixed->initial[1].velocity_mps[1] == 0.);
    auto a = sample(plan, 0, 1111), b = sample(plan, 1111, 65536 - 1111);
    CHECK(a && b);
    if (!a || !b || !outcome) return;
    auto parts = std::array{*a, *b};
    const auto merged = aggregate(plan, parts);
    CHECK(merged && merged->counts.hits == outcome->counts.hits);
    CHECK(merged && merged->statistics.earliest_s == outcome->statistics.earliest_s);
    ++parts[1].first;
    CHECK(!aggregate(plan, parts));
    --parts[1].first;
    ++parts[1].statistics.first[0];
    CHECK(!aggregate(plan, parts));
    parts[1] = *b;
    plan.dynamics = Dynamics::rectilinear;
    CHECK(!aggregate(plan, parts));
    const auto full = trial(plan, 31);
    CHECK(full && full->initial[1].velocity_mps[1] != 0.);
    CHECK(full && full->initial[1].position_m == fixed->initial[1].position_m);
    CHECK(!sample(plan, 65535, 2) && !sample(plan, 0, 0));
    CHECK(!trial(plan, 65536));
    plan.options.bins = 0;
    CHECK(!run(plan));
}

/// @brief Exercise mixed-coordinate sampling, a retrograde orbit and the differential map.
void coordinates() {
    auto pair = crossing(.37);
    Study plan{{pair, {}, {1., 0., 1., .01, 0., 512}, 9, 4, .95}, Dynamics::alternate};
    auto mean = equinoctial(plan);
    CHECK(mean && mean->elements[0] && mean->elements[1]);
    if (!mean) return;
    CHECK(mean->elements[0]->pole == 1 && mean->elements[1]->pole == -1);
    auto inclined = plan;
    inclined.ensemble.nominal[1] = {{1., 0., 0.}, {0., -.5, std::sqrt(.75)}};
    auto chart = equinoctial(inclined);
    CHECK(chart && chart->elements[1] && chart->elements[1]->pole == 1);
    auto exact = trial(*mean, 0);
    CHECK(exact && exact->entry_s && exact->distance_m < 1e-7);
    plan.ensemble.factor[1][0] = 1e-6;
    plan.ensemble.factor[8][0] = 1e-6;
    auto mixed = equinoctial(plan, {false, true});
    CHECK(mixed && !mixed->elements[0] && mixed->elements[1]);
    if (!mixed) return;
    auto a = trial(plan, 0), b = trial(*mixed, 0);
    CHECK(a && b);
    if (a && b) {
        CHECK(a->initial[0].position_m == b->initial[0].position_m);
        for (unsigned j = 0; j < 3; ++j) {
            CHECK(std::abs(a->initial[1].position_m[j] - b->initial[1].position_m[j]) < 1e-10);
            CHECK(std::abs(a->initial[1].velocity_mps[j] - b->initial[1].velocity_mps[j]) < 1e-10);
        }
    }
    auto out = run(*mixed);
    CHECK(out && out->usage.shared_noise && out->usage.equinoctial);
    CHECK(!equinoctial(*mixed));
    mixed->elements[1]->pole = 0;
    CHECK(!run(*mixed));
    plan.dynamics = Dynamics::position_only;
    CHECK(!equinoctial(plan));
    const auto linear = run(plan);
    CHECK(linear && linear->usage.fixed_velocity && linear->usage.shared_noise);
}

/// @brief Check the Kepler floor in an analytic equatorial chart and a tilted singular chart.
void kepler_covariance() {
    Study plan{{crossing(0.), {}, {1., 0., 1., .01, 0., 512}, 9, 4, .95}};
    std::array<Matrix6, 2> p{};
    KeplerAudit audit{};
    // At (r,v)=(x,y) on a unit circle, dchi = -dz/2 and dpsi = dvz/2.
    // The signed element eigenvalues are -1/4 and 3/4 before clipping.
    p[0][2][2] = p[0][5][5] = 1.;
    p[0][2][5] = p[0][5][2] = 2.;
    CHECK(!joint_factor(p[0], p[1]));
    const auto mapped = prepare_kepler(plan, p, audit);
    CHECK(mapped && audit.policy == pc::CovariancePolicy::cara && audit.objects[0].evaluated);
    if (!mapped) return;
    const auto& a = audit.objects[0];
    CHECK(a.clipped == 1 && a.original_eigenvalues.front() == -.25 &&
          a.adjusted_eigenvalues.front() == 0. && a.adjusted_eigenvalues.back() == .75);
    CHECK(audit.objects[1].evaluated && audit.objects[1].clipped == 0);
    const auto& f = mapped->ensemble.factor;
    for (unsigned i = 0; i < 12; ++i)
        for (unsigned j = 0; j < 12; ++j) {
            double covariance{};
            for (unsigned k = 0; k < 12; ++k)
                covariance += f[i][k] * f[j][k];
            const double target =
                (i == 3 || i == 4) && (j == 3 || j == 4) ? (i == j ? .375 : -.375) : 0.;
            CHECK(std::abs(covariance - target) < 2e-16);
        }
    const auto rejected = prepare_kepler(plan, p, audit, pc::CovariancePolicy::strict);
    CHECK(!rejected && rejected.error() == Error::covariance && a.clipped == 0 && a.evaluated &&
          a.original_eigenvalues == a.adjusted_eigenvalues);
    p[0][5][2] = 1.;
    CHECK(!prepare_kepler(plan, p, audit) && !a.evaluated);
    p[0][2][5] = 1.;
    CHECK(prepare_kepler(plan, p, audit) && a.clipped == 0);
    // A much larger independent in-plane variance must not hide a negative inclination mode.
    p[0][0][0] = 1.;
    p[0][2][2] = p[0][5][5] = 1.e-250;
    p[0][2][5] = p[0][5][2] = 2.e-250;
    CHECK(prepare_kepler(plan, p, audit) && a.clipped == 1 &&
          a.original_eigenvalues.front() == -2.5e-251);
    CHECK(!prepare_kepler(*mapped, p, audit));
    plan.ensemble.factor[0][0] = 1.;
    CHECK(!prepare_kepler(plan, p, audit));
    plan.ensemble.factor = {};
    plan.dynamics = Dynamics::rectilinear;
    CHECK(!prepare_kepler(plan, p, audit));

    // A position-only Cartesian covariance retains three deterministic modes in either chart.
    plan.dynamics = Dynamics::alternate;
    plan.ensemble.nominal = crossing(.37);
    plan.ensemble.nominal[0] = {{1., 0., 0.}, {0., -.5, std::sqrt(.75)}};
    p = {};
    for (auto& object : p)
        for (unsigned i = 0; i < 3; ++i)
            object[i][i] = (i + 1) * 1.e-8;
    auto singular = prepare_kepler(plan, p, audit);
    CHECK(singular && run(*singular));
    for (const auto& object : audit.objects)
        CHECK(object.evaluated && object.clipped == 0 && object.original_eigenvalues[0] == 0. &&
              object.original_eigenvalues[2] == 0. && object.original_eigenvalues[3] > 0.);
    // Independently apply the epoch Jacobian to a known diagonal Cartesian square root.
    auto direct = plan;
    for (unsigned i = 0; i < 12; ++i)
        direct.ensemble.factor[i][i] = std::sqrt(p[i / 6][i % 6][i % 6]);
    const auto reference = equinoctial(direct);
    CHECK(reference);
    if (reference && singular)
        for (unsigned i = 0; i < 12; ++i)
            for (unsigned j = 0; j <= i; ++j) {
                double difference{};
                for (unsigned k = 0; k < 12; ++k) {
                    const auto& lhs = singular->ensemble.factor;
                    const auto& rhs = reference->ensemble.factor;
                    difference += lhs[i][k] * lhs[j][k] - rhs[i][k] * rhs[j][k];
                }
                CHECK(std::abs(difference) < 2.e-22);
            }
    CHECK(!prepare_kepler(plan, p, audit, pc::CovariancePolicy::strict));
    for (auto& object : p)
        for (unsigned i = 3; i < 6; ++i)
            object[i][i] = 1.e-10;
    CHECK(prepare_kepler(plan, p, audit, pc::CovariancePolicy::strict));
}

/// @brief Shallow rotating minima involve cancellation of speed and radial curvature.
void shallow() {
    constexpr double tilt = .0002, phase = .002;
    const double c = std::cos(phase), s = std::sin(phase);
    Pair p{CartesianState{{1., 0, 0}, {0, 1., 0}},
           CartesianState{{c, s * std::cos(tilt), s * std::sin(tilt)},
                          {-s, c * std::cos(tilt), c * std::sin(tilt)}}};
    Window w{1., -2., 2., 1e-4, 0., 8192};
    auto result = evaluate(p, w, Dynamics::two_body);
    CHECK(result && !result->entry_s);
    CHECK(result &&
          std::abs(result->distance_m - 2 * std::sin(.5 * phase) * std::cos(.5 * tilt)) < 1e-12);
    CHECK(result && std::abs(result->closest_s + .5 * phase) < 1e-7);
    p[1] = {{-1., 0, 0}, {0, -1., 0}};
    auto plateau = evaluate(p, w, Dynamics::two_body);
    CHECK(plateau && !plateau->entry_s && std::abs(plateau->distance_m - 2.) < 1e-14);
}

/// @brief Event resolution cannot be relaxed by widening the requested report tolerance.
void resolution() {
    auto p = crossing(.37);
    Window w{1., 0., .5, 1.e-7, 0., 512};
    for (auto method : {Dynamics::two_body, Dynamics::alternate}) {
        auto event = evaluate(p, w, method, .05);
        CHECK(event && event->entry_s && event->distance_m < w.radius_m);
    }
    const auto finite = plan_trials(1., std::numeric_limits<double>::denorm_min(), .95, 777);
    CHECK(finite && finite->trials == 777 && !finite->meets_target);
}

/// @brief Resolve submicrometer radial offsets on circular counter-rotating orbits.
void near_tangent() {
    constexpr double mu = 3.986004418e14, epoch = .0125;
    const auto circular = [&](double r, double sign) {
        const double v = sign * std::sqrt(mu / r);
        const double c = std::cos(epoch * v / r), s = std::sin(epoch * v / r);
        return CartesianState{{r * c, -r * s, 0}, {v * s, v * c, 0}};
    };
    for (double offset : {-5.e-7, 0., 5.e-7}) {
        Pair pair{circular(7000000., 1.), circular(7000015. + offset, -1.)};
        for (auto dynamics : {Dynamics::two_body, Dynamics::alternate}) {
            Window window{mu, -90., 90., 15., 0., 8192};
            auto result = evaluate(pair, window, dynamics);
            if (offset == 0.) {
                CHECK(result == std::unexpected(Error::unresolved_contact));
                continue;
            }
            CHECK(result && result->entry_s.has_value() == (offset < 0));
            CHECK(result && std::abs(result->distance_m - 15. - offset) < 5.e-9);
            window.guard_m = 1.e-6;
            CHECK(evaluate(pair, window, dynamics) == std::unexpected(Error::unresolved_contact));
        }
    }
}

/// @brief A distant window edge cannot inflate anomaly uncertainty at a resolved earlier pass.
void wide_window() {
    constexpr double mu = 3.986004418e14;
    const auto orbit = [&](double radius, double sign) {
        const double v = sign * std::sqrt(mu / radius);
        const double angle = 10 * v / radius;
        const double c = std::cos(angle), s = std::sin(angle);
        return CartesianState{{radius * c, -radius * s, 0}, {v * s, v * c, 0}};
    };
    for (double offset : {-3.e-6, 3.e-6}) {
        const Pair pair{orbit(7000000., 1.), orbit(7000015. + offset, -1.)};
        for (auto dynamics : {Dynamics::two_body, Dynamics::alternate}) {
            for (double end : {20., 2000.}) {
                Window w{mu, 0., end, 15., 0., 8192};
                auto event = evaluate(pair, w, dynamics);
                CHECK(event && event->entry_s.has_value() == (offset < 0));
                CHECK(event && std::abs(event->closest_s - 10.) < 1.e-7);
                w.guard_m = 4.e-6;
                CHECK(evaluate(pair, w, dynamics) == std::unexpected(Error::unresolved_contact));
            }
        }
    }
}

/// @brief An angular perturbation below one ulp of longitude can still change a Cartesian
/// component.
void small_draw() {
    Study plan{{crossing(0.), {}, {1., 0., 0., .01, 0., 512}, 33, 1, .95}};
    constexpr double longitude = std::numbers::pi / 2;
    plan.elements[0] = Elements{{1., 0., 0., 0., 0., longitude}, 1};
    plan.ensemble.nominal[0] = {};
    plan.ensemble.factor[5][0] = 1.e-17;
    auto draw = orbital_sampling::draw(plan.ensemble, 0);
    CHECK(draw);
    if (!draw) return;
    const auto delta = (*draw)[0].velocity_mps[2];
    CHECK(delta != 0. && longitude + delta == longitude);
    auto result = trial(plan, 0);
    CHECK(result &&
          std::abs(result->initial[0].position_m[0] - (std::cos(longitude) - delta)) < 1.e-31);
}

/// @brief A well-resolved early minimum cannot exclude a less certain late contact.
void repeated_grazing() {
    constexpr double mu = 3.986004418e14, r = 7000000., s = 7000015. + 5.e-7;
    const double v = std::sqrt(mu / r), w = std::sqrt(mu / s);
    const double end = 2 * std::numbers::pi / (v / r + w / s) - 4.e-7;
    const Pair pair{CartesianState{{r, 0, 0}, {0, v, 0}}, CartesianState{{s, 0, 0}, {0, -w, 0}}};
    for (auto dynamics : {Dynamics::two_body, Dynamics::alternate}) {
        for (double start : {1., 0.}) {
            const Window window{mu, start, end, 15., 0., 8192};
            CHECK(evaluate(pair, window, dynamics) == std::unexpected(Error::unresolved_contact));
        }
    }
}

/// @brief Compare large angular uncertainty against the exact finite-window crossing integral.
void angular() {
    constexpr double sigma = .1, half = .04, radius = 1e-5;
    Study plan{{crossing(0.), {}, {1., -half, half, radius, 0., 512}, 57, 32768, .95}};
    // Differential of the retrograde circular state's angle, with a shared random column.
    plan.ensemble.factor[7][0] = sigma;
    plan.ensemble.factor[9][0] = sigma;
    auto angular = equinoctial(plan);
    CHECK(angular);
    if (!angular) return;
    const double exact =
        std::erf((2 * half + 2 * std::asin(.5 * radius)) / (std::numbers::sqrt2 * sigma));
    auto result = run(*angular);
    CHECK(result &&
          std::abs(result->probability - exact) < 5 * std::sqrt(exact * (1 - exact) / 32768));
    auto euclidean = run(plan);
    CHECK(euclidean && euclidean->probability < .05);
}

/// @brief Compare confidence and sigma parameterizations with exact low-count formulas.
void intervals() {
    // Independent 80-digit binomial CDF inversion at 2,000 hits.
    const auto rare = limits({20'000'000'000, 2000}, .9999);
    CHECK(rare && std::abs(rare->central.lower - 9.153497676431969348421e-8) < 1.e-20);
    CHECK(rare && std::abs(rare->central.upper - 1.089883730540639736823e-7) < 1.e-20);
    auto zero = limits({200, 0}, .95);
    CHECK(zero && zero->probability == 0 && zero->central.lower == 0);
    CHECK(zero && std::abs(zero->central.upper + std::expm1(std::log(.025) / 200)) < 2e-15);
    auto sigma = sigma_limits({200, 0}, 2.);
    CHECK(sigma && std::abs(sigma->central.confidence - .9544997361036416) < 1e-15);
    CHECK(!limits({0, 0}, .95) && !limits({1, 2}, .95));
    CHECK(!sigma_limits({8, 2}, -2.) && !sigma_limits({8, 2}, 0.));
    CHECK(!limits({2, 1}, 1.) && !limits({2, 1}, .0));
}

/// @brief Compare both anomaly solvers and a separate chord search with analytic minima.
void elliptic_sweep() {
    test::Passes cases;
    unsigned hits = 0;
    for (unsigned i = 0; i < 3000; ++i) {
        auto item = cases.next();
        CHECK(item);
        if (!item) continue;
        const auto& [initial, window, minimum] = *item;
        const bool hit = minimum <= window.radius_m;
        const auto chord = orbital_sampling::contact(initial, window);
        CHECK(chord && chord->hit == hit);
        for (auto dynamics : {Dynamics::two_body, Dynamics::alternate}) {
            const auto event = evaluate(initial, window, dynamics);
            CHECK(event && event->entry_s.has_value() == hit);
            CHECK(event && std::abs(event->distance_m - minimum) < 1.e-8);
        }
        hits += hit;
    }
    CHECK(hits == 1451);
}

/// @brief Test a cross block and a capped design against exact two-sided binomial limits.
void design() {
    Matrix6 a{}, b{}, cross{};
    for (int i = 0; i < 6; ++i)
        a[i][i] = b[i][i] = 1.;
    cross[0][1] = .5;
    auto factor = joint_factor(a, b, cross);
    CHECK(factor && (*factor)[7][0] == .5 && std::abs((*factor)[7][7] - std::sqrt(.75)) < 1e-15);
    cross[0][1] = 1.;
    CHECK(!joint_factor(a, b, cross));
    const auto recommendation = plan_trials(.01, .2, .95, 100000);
    CHECK(recommendation && recommendation->meets_target && recommendation->trials <= 100000);
    const auto capped = plan_trials(1e-7, .1, .95, 4096);
    CHECK(capped && !capped->meets_target && capped->trials == 4096);
    CHECK(!plan_trials(0., .1, .95, 4096));
    CHECK(!plan_trials(.1, 0., .95, 4096));
}
} // namespace

/// @brief Execute the deterministic and stochastic regression checks.
/// @return Nonzero on any failed assertion.
int main() {
    linear();
    orbital();
    distribution();
    coordinates();
    kepler_covariance();
    shallow();
    resolution();
    near_tangent();
    small_draw();
    wide_window();
    repeated_grazing();
    intervals();
    angular();
    elliptic_sweep();
    design();
    return finish();
}
