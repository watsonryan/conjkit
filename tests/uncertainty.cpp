/**
 * @file uncertainty.cpp
 * @brief Exercise common density corrections, single-object replacement and dilution search.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/uncertainty.hpp>
#include <conjkit/foster.hpp>
#include <numbers>
#include <cmath>
#include <limits>
#include <iostream>
#include <iomanip>
#include <string_view>
using namespace conjkit;
using namespace conjkit::uncertainty;
/// @brief Catch narrow-axis variance loss during a rotated RTN congruence and projection.
void narrow_encounter() {
    // A 3-4-5 radial direction gives principal means of exactly 40 km and 5 m.
    // Integrate along the original radial and transverse directions independently
    // using validation/moments.py on the diagonal sums (2^30+2,5) and (2^30,3).
    const encounter::Object a{{{4200000, 5600000, 0}, {-6000, 4500, 0}},
                              {0},
                              encounter::Frame::gcrf,
                              encounter::Basis::rtn,
                              {{{1073741824., 0, 0}, {0, 3, 0}, {0, 0, 2}}}};
    const encounter::Object b{{{4223996, 5632003, 5}, {-6000, 4500, 5}},
                              {0},
                              a.frame,
                              encounter::Basis::inertial,
                              {{{2, 0, 0}, {0, 2, 0}, {0, 0, 2}}}};
    const encounter::CrossCovariance joint{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}};
    for (bool dependent : {false, true}) {
        const encounter::Dependence model =
            dependent ? encounter::Dependence{joint} : encounter::Independent{};
        for (bool swap : {false, true}) {
            auto e = encounter::prepare(swap ? b : a, swap ? a : b, model, {1, 2});
            CHECK(e && e->offset_s == -1.);
            if (!e) continue;
            const auto result = pc::disk(e->plane, {1.});
            CHECK(result);
            if (!result) continue;
            const double reference = dependent ? 8.546374871118922e-8 : 2.9237417904397513e-7;
            CHECK(std::abs(result->sigma_m[1] / std::sqrt(dependent ? 3. : 5.) - 1) < 1.e-13);
            CHECK(std::abs(result->absolute_mean_m[1] - 5) < 1.e-12);
            CHECK(std::abs(result->probability / reference - 1) < 1.e-12);
        }
    }
}
/// @brief Build marginals from independent errors plus one common random variable.
void state_correlation() {
    const StateDriver first{.25, {4, 0, 0, .5, 2, 1}};
    const StateDriver second{.5, {2, 0, 0, -.25, 0, .5}};
    auto generate = [](StateDriver d, double speed) {
        rates::Gaussian state{};
        state.mean = {{7.e6, 0, 0}, {0, speed, 0}};
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                const double scale = d.sigma * d.sigma;
                state.position_m2[i][j] =
                    (i == j ? 4. : 0.) + scale * d.sensitivity[i] * d.sensitivity[j];
                state.velocity_position_m2ps[i][j] =
                    scale * d.sensitivity[i + 3] * d.sensitivity[j];
                state.velocity_m2ps2[i][j] =
                    (i == j ? .25 : 0.) + scale * d.sensitivity[i + 3] * d.sensitivity[j + 3];
            }
        return State{state, {0}, encounter::Frame::gcrf};
    };
    const auto a = generate(first, 7500.), b = generate(second, -7500.);
    const auto study = dcp(a, b, {1., 1.}, {1.}, first, second);
    CHECK(study && study->corrected.disk && study->independent.disk);
    if (!study || !study->corrected.disk) return;
    // The common displacement cancels. Independent position noise sums to 8 I.
    CHECK(std::abs(study->corrected.disk->probability / -std::expm1(-1. / 16.) - 1.) < 1.e-13);
    CHECK(study->cross[4][0] == .5 && study->cross[0][4] == 0.);
    CHECK(study->baseline.position_m2[0][0] == 10.);
    CHECK(study->adjusted.position_m2[0][0] == 8.);
    CHECK(study->adjusted.velocity_position_m2ps == Covariance3{});
    CHECK(study->adjusted.velocity_m2ps2[1][1] == .75);
    CHECK(study->adjusted.velocity_m2ps2[1][0] == .125);
    CHECK(study->adjusted.mean.velocity_mps[1] == -15000.);
    const auto swapped = dcp(b, a, {1., 1.}, {1.}, second, first);
    CHECK(swapped && swapped->cross[0][4] == .5 &&
          swapped->adjusted.velocity_m2ps2 == study->adjusted.velocity_m2ps2);
    auto mismatch = a;
    mismatch.frame = encounter::Frame::eme2000;
    CHECK(!dcp(mismatch, b, {1., 1.}, {1.}, first, second));
    CHECK(!dcp(a, b, {1., 1.}, {1.}, first, second, 1.1));
    // The driver square is 2^30 - 4 + 2^-28, whose last term is lost in binary64.
    const StateDriver common{1., {32768. - 0x1p-14, 0., 0., 0., 0., 0.}};
    auto left = generate({}, 7500.), right = generate({}, -7500.);
    left.distribution.position_m2[0][0] = right.distribution.position_m2[0][0] = 0x1p30;
    const auto narrow = dcp(left, right, {1., 1.}, {1.}, common, common);
    CHECK(narrow && narrow->adjusted.position_m2[0][0] == 8. - 0x1p-27);
    CHECK(narrow && narrow->corrected.geometry.plane.yy_m2 == 8. - 0x1p-27);
    auto excessive = second;
    excessive.sensitivity[5] = 20.;
    CHECK(!dcp(a, b, {1., 1.}, {1.}, first, excessive, 0.));
    CHECK(!relative(a.distribution, b.distribution, Dependence{}));
    auto bad = study->cross;
    bad[0][4] = 8.; // impossible even though the position-only block is valid
    CHECK(!relative(a.distribution, b.distribution, bad));
    auto zero = first;
    zero.sigma = 0.;
    const auto independent = dcp(a, b, {1., 1.}, {1.}, zero, second);
    CHECK(independent && independent->cross == Matrix6{} &&
          independent->adjusted.position_m2 == study->baseline.position_m2);
    Matrix6 diagonal{};
    for (unsigned i = 0; i < 6; ++i)
        diagonal[i][i] = i < 3 ? 1. : 0.;
    const StateDriver exact{1., {1., 0., 0., 0., 0., 0.}};
    // This product rounds to one but exceeds it by 2^-53 - 2^-105.
    const StateDriver excess{1. + 0x1p-52, {1. - 0x1p-53, 0., 0., 0., 0., 0.}};
    CHECK(!cross_covariance(diagonal, diagonal, excess, exact, .5));
    CHECK(cross_covariance(diagonal, diagonal, exact, exact));
    diagonal[0][1] = .5;
    CHECK(!cross_covariance(diagonal, diagonal, exact, exact));
}
/// @brief Compare finite-radius dilution to a Bessel root and independent chi-square series.
void dilution_studies() {
    // For distance 2 and radius 1 the isotropic optimum solves I0(2/v)=2 I1(2/v).
    // v=1.7251493433373415143. Sum the noncentral chi-square CDF at 1/v.
    constexpr double peak = .0922591461366260503241291757474;
    constexpr double nominal = .0650522353880278360211177716750;
    Pair p{{2., 0.}, {4., 0., 4.}, {1., 0., 1.}};
    auto common = dilution(p, {1.});
    CHECK(common && common->flags == 11 && common->maximum_pc && common->profiles.size() == 1);
    if (!common || !common->maximum_pc) return;
    CHECK(std::abs(common->nominal / nominal - 1.) < 1.e-12);
    CHECK(std::abs(*common->maximum_pc / peak - 1.) < 1.e-12);
    const auto& profile = common->profiles.front();
    CHECK(std::abs(profile.trials[profile.peak].sigma_factor - .58739243157149063) < 1.e-7);
    auto split = dilution(p, {1.}, {Scaling::separate});
    CHECK(split && split->flags == 11 && split->maximum_pc && split->profiles.size() == 2);
    if (!split || !split->maximum_pc) return;
    CHECK(std::abs(*split->maximum_pc / peak - 1.) < 1.e-12);
    const auto& first = split->profiles.front();
    const auto& second = split->profiles.back();
    CHECK(first.diluted &&
          std::abs(first.trials[first.peak].sigma_factor - .42577850560395293) < 1.e-7);
    CHECK(second.diluted && second.trials[second.peak].sigma_factor == 0.);
    CHECK(std::abs(second.trials[second.peak].probability / .073472602043352032 - 1.) < 1.e-12);
    CHECK(dilution(p, {1.}, {Scaling::primary})->flags == 10);
    CHECK(dilution(p, {1.}, {Scaling::secondary})->flags == 1);
    auto limited = dilution(p, {1.}, {.budget = 5});
    CHECK(limited && !limited->flags && !limited->maximum_pc && !limited->profiles[0].converged);
    CHECK(!dilution(p, {1.}, {.threshold = -1.}));
    p.mean_m = {1., 0.};
    auto tangent = dilution(p, {1.});
    CHECK(tangent && tangent->maximum_pc == .5 &&
          tangent->profiles[0].trials[tangent->profiles[0].peak].sigma_factor == 0.);
    p.mean_m = {0., 0.};
    CHECK(dilution(p, {1.})->maximum_pc == 1.);
    auto nearly_certain = dilution(p, {100.});
    CHECK(nearly_certain && nearly_certain->nominal == 1. &&
          nearly_certain->profiles.front().trials.front().source == uncertainty::Source::rounded);
    p.primary.yy = 8.;
    auto anisotropic = dilution(p, {100.});
    CHECK(anisotropic && anisotropic->nominal > .999999);
    p.primary.yy = 4.;
    p.secondary = {};
    CHECK(dilution(p, {1.}, {Scaling::separate})->flags == 10);
    std::swap(p.primary, p.secondary);
    CHECK(dilution(p, {1.}, {Scaling::separate})->flags == 1);
    p = {{2., 0.}, {.4, 0., .4}, {.6, 0., .6}};
    const auto robust = dilution(p, {1.}, {.search_growth = true});
    CHECK(robust && robust->flags == 0 && robust->maximum_pc == robust->nominal);
    if (robust) {
        const auto& full = robust->profiles[0];
        CHECK(std::abs(full.trials[full.peak].probability / peak - 1.) < 1.e-12);
        CHECK(full.trials[full.peak].sigma_factor > 1.);
    }
    const auto shallow =
        dilution({{2., 0.}, {1.e-4, 0., 1.e-4}, {1., 0., 1.}}, {1.}, {Scaling::primary});
    CHECK(shallow && shallow->flags == 0 && shallow->maximum_pc == shallow->nominal);
    p.primary.xy = 1.;
    CHECK(!dilution(p, {1.}));
}
/// @brief Check projection at refined closest approach and missing-marginal replacement.
void single_object() {
    encounter::Object a{{{7.e6, 0., 0.}, {0., 7500., 0.}},
                        {0},
                        encounter::Frame::gcrf,
                        encounter::Basis::rtn,
                        {{{1., 0., 0.}, {0., 2., 0.}, {0., 0., 3.}}}};
    auto b = a;
    b.basis = encounter::Basis::inertial;
    b.state = {{7.e6 + 3., 2., 0.}, {0., 7499., 0.}};
    const auto pair = project(a, b, {.01, 3.});
    CHECK(pair);
    if (!pair) return;
    const pc::Plane known{pair->mean_m, pair->primary.xx, pair->primary.xy, pair->primary.yy};
    auto guessed = frisbee(known, {1.}, Object::secondary);
    CHECK(guessed && guessed->changed == Object::secondary && guessed->replacement_variance == 8.);
    CHECK(guessed && guessed->plane.xx_m2 + guessed->plane.yy_m2 == 12.);
    CHECK(!frisbee(known, {1.}, Object::both));
    for (auto region : {pc::FosterRegion::square, pc::FosterRegion::equal_area_square}) {
        const auto result = frisbee({{3., 0.}, 1., 0., 1.}, {1.}, Object::primary, {region});
        const double w = region == pc::FosterRegion::square ? 1. : std::sqrt(std::numbers::pi) / 2.;
        const double den = 3. * std::numbers::sqrt2;
        const double mass = .5 * (std::erf((3. + w) / den) - std::erf((3. - w) / den)) *
                            std::erf(w / std::numbers::sqrt2);
        CHECK(result && result->replacement_variance == 8. &&
              std::abs(result->estimate.probability / mass - 1.) < 1.e-12);
    }
    const auto inside = frisbee({{0., 0.}, 1., 0., 1.}, {1.}, Object::primary);
    CHECK(inside && inside->replacement_variance == 0. &&
          std::abs(inside->estimate.probability + std::expm1(-.5)) < 1.e-15);
    CHECK(!project(a, b, {.01, 1.}));
    auto one = project(a, b.state, {.01, 3.});
    CHECK(one && one->xx_m2 + one->yy_m2 == 4.);
    CHECK(one && frisbee(*one, {1.}, Object::secondary)->replacement_variance == 8.);
    CHECK(!project(a, b.state, {.01, 1.}));
}
/// @brief Read a pair of normalized external test vectors from the pinned fixture checker.
/// @return Zero if a complete fixture gives a valid native calculation.
int reference() {
    char method{};
    double radius{};
    if (!(std::cin >> method >> radius)) return 2;
    std::array<State, 2> state{};
    std::array<StateDriver, 2> driver{};
    std::array<encounter::Object, 2> object{};
    for (unsigned k = 0; k < 2; ++k) {
        auto& g = state[k].distribution;
        for (auto& v : g.mean.position_m)
            std::cin >> v;
        for (auto& v : g.mean.velocity_mps)
            std::cin >> v;
        for (auto& row : g.position_m2)
            for (auto& v : row)
                std::cin >> v;
        state[k].frame = encounter::Frame::eme2000;
        const auto basis = method == 'D' ? encounter::Basis::inertial : encounter::Basis::rtn;
        object[k] = {g.mean, {0}, state[k].frame, basis, g.position_m2};
        if (method == 'D') {
            for (auto& row : g.velocity_position_m2ps)
                for (auto& v : row)
                    std::cin >> v;
            for (auto& row : g.velocity_m2ps2)
                for (auto& v : row)
                    std::cin >> v;
            std::cin >> driver[k].sigma;
            for (auto& v : driver[k].sensitivity)
                std::cin >> v;
        }
    }
    if (!std::cin || (std::cin >> std::ws).peek() != EOF) return 2;
    std::cout << std::setprecision(17);
    const encounter::Limits limits{1.e-6, 60.};
    if (method == 'D') {
        auto study = dcp(state[0], state[1], limits, {radius}, driver[0], driver[1]);
        if (!study) {
            std::visit(
                [&](auto e) {
                    std::cerr << "dcp error " << study.error().index() << " code "
                              << static_cast<int>(e) << "\n";
                },
                study.error());
            return 3;
        }
        if (!study->corrected.disk) return 3;
        std::cout << study->corrected.disk->probability << '\n';
        return 0;
    }
    if (method == 'P') {
        const auto p = project(object[0], object[1], limits);
        if (!p) return 4;
        const auto q = frisbee(*p, {radius});
        if (!q) return 5;
        std::cout << q->estimate.probability << '\n';
    } else if (method == 'A' || method == 'B') {
        const unsigned k = method == 'A' ? 1 : 0;
        const auto known = project(object[k], object[1 - k].state, limits);
        if (!known) return 4;
        const auto q = frisbee(*known, {radius}, k ? Object::primary : Object::secondary,
                               {pc::FosterRegion::equal_area_square});
        if (!q) return 5;
        std::cout << q->estimate.probability << '\n';
    } else if (method == 'F') {
        const auto known = project(object[0], object[1].state, limits);
        if (!known) return 4;
        auto q = frisbee(*known, {radius}, Object::secondary);
        if (!q) return 5;
        std::cout << q->estimate.probability << '\n';
    } else if (method == 'C' || method == 'S') {
        const auto p = project(object[0], object[1], limits);
        if (!p) return 4;
        auto q = dilution(*p, {radius}, {method == 'C' ? Scaling::common : Scaling::separate});
        if (!q || !q->maximum_pc || !q->flags) return 6;
        std::cout << *q->maximum_pc << ' ' << *q->flags << '\n';
    } else
        return 2;
    return 0;
}
/// @brief Test independent calculations on diagonal and inclined encounters.
/// @param argc Argument count including the executable.
/// @param argv Optional reference driver selector.
/// @return Nonzero on any invalid correction, maximization or failure handling.
int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--reference") return reference();
    if (argc != 1) return 2;
    narrow_encounter();
    state_correlation();
    dilution_studies();
    single_object();
    encounter::Object a{{{7e6, 0, 0}, {0, 7500, 0}},
                        {0},
                        encounter::Frame::gcrf,
                        encounter::Basis::inertial,
                        {{{4, 0, 0}, {0, 4, 0}, {0, 0, 4}}}};
    auto b = a;
    b.state = {{7000003, 0, 0}, {0, -7500, 0}};
    const Driver d{0.25, {4., 0., 0.}};
    auto corrected = correlate(a, b, {1, 1}, {1.}, d, d, 1.);
    CHECK(corrected && corrected->independent.disk && corrected->corrected.disk);
    CHECK(corrected && corrected->cross.primary_secondary_m2[0][0] == 1);
    CHECK(corrected && corrected->independent.geometry.plane.yy_m2 == 8);
    CHECK(corrected && corrected->corrected.geometry.plane.yy_m2 == 6);
    const auto expected = pc::disk({{3, 0}, 6, 0, 8}, {1.});
    CHECK(expected && corrected &&
          std::abs(corrected->corrected.disk->probability - expected->probability) < 1e-14);
    auto reverse = correlate(a, b, {1, 1}, {1.}, d, d, -1.);
    CHECK(reverse && reverse->corrected.geometry.plane.yy_m2 == 10);
    CHECK(!correlate(a, b, {1, 1}, {1.}, d, d, 1.01));
    CHECK(!correlate(a, b, {1, 1}, {1.}, {1., {3., 0., 0.}}, d, 0.));
    CHECK(!correlate(a, b, {1, 1}, {1.}, d, {0., {}}, 0.5));
    CHECK(!correlate(a, b, {1, 1}, {-1.}, d, d, 0.5));
    auto wide = a;
    wide.covariance_m2[0][0] = 0x1p30;
    auto other = wide;
    other.state = b.state;
    const Driver shared{1., {32768. - 0x1p-14, 0., 0.}};
    const auto residual = correlate(wide, other, {1, 1}, {1.}, shared, shared, 1.);
    // The common response squared loses 2^-28 if rounded before differencing.
    CHECK(residual && residual->corrected.geometry.plane.yy_m2 == 8. - 0x1p-27);
    // (1+2^-52)(1-2^-52) rounds to one but leaves a positive residual.
    const Driver inside{1. + 0x1p-52, {1. - 0x1p-52, 0., 0.}};
    auto unit = a;
    unit.covariance_m2[0][0] = 1.;
    CHECK(correlate(unit, b, {1, 1}, {1.}, inside, d, .5));
    Pair p{{3, 0}, {4, 0, 4}, {1, 0, 1}};
    auto f = frisbee(p, {.1});
    CHECK(f && f->changed == Object::primary && f->replacement_variance == 8);
    CHECK(f && f->plane.xx_m2 == 9 && f->plane.yy_m2 == 1 && f->plane.xy_m2 == 0);
    std::swap(p.primary, p.secondary);
    CHECK(frisbee(p, {.1})->changed == Object::secondary);
    p.mean_m = {0, 0};
    CHECK(frisbee(p, {.1})->changed == Object::neither);
    p = {{1, 0}, {1, 0, 1}, {1, 0, 1}};
    auto result = maximum(p, {.001}, {Object::both, .1, 2., 1e-7, 96});
    CHECK(result && result->converged && result->diluted && result->trials.size() <= 96);
    CHECK(result && std::abs(result->trials[result->peak].sigma_factor - .5) < 1e-5);
    CHECK(result &&
          result->trials[result->peak].estimate->probability > result->nominal.probability);
    auto edge = maximum(p, {.001}, {Object::primary, .2, 1., 1e-7, 96});
    CHECK(edge && edge->trials[edge->peak].sigma_factor == .2);
    auto limited = maximum(p, {.001}, {Object::both, .1, 2., 1e-12, 17});
    CHECK(limited && !limited->converged && !limited->diluted);
    CHECK(!maximum(p, {.001}, {Object::both, 0., 1., 1e-4, 128}));
    CHECK(!maximum(p, {.001}, {Object::neither, .5, 1., 1e-4, 128}));
    p.primary.xy = 2;
    CHECK(!frisbee(p, {.1}));
    CHECK(!maximum(p, {.001}, {Object::both, .5, 1., 1e-5, 128}));
    Pair extreme{{1., 0.}, {1e-50, 0, 1e-50}, {1., 0, 1.}};
    const auto tiny = maximum(extreme, {1.}, {Object::primary, 1e-150, 1., 1e-5, 100});
    CHECK(tiny && !tiny->converged && !tiny->trials[1].estimate);
    Pair tiny_pivot{{0, 0x1p-539}, {1., 0x1.cp-538, 0x1p-1074}, {1., 0., 1.}};
    const auto tiny_hit = frisbee(tiny_pivot, {1.});
    CHECK(tiny_hit && tiny_hit->changed == Object::neither);
    return finish();
}
