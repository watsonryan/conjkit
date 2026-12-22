/**
 * @file rates.cpp
 * @brief Check Gaussian sphere flux, analytical time reduction and sampled rate histories.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include <conjkit/rates.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace {
using namespace conjkit;
using namespace conjkit::rates;

/// @brief Unit-radius, unit-variance, unit-speed encounter at zero miss.
constexpr Covariance3 identity{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
/// @brief Constant velocity, fixed isotropic position covariance.
constexpr Arc straight{{{{0, 0, 0}, {1, 0, 0}}, identity}};
/// @brief Unbounded straight-line disk probability at unit radius.
const double disk_mass = -std::expm1(-.5);
/// @brief Gaussian density at radius one on the unit-variance sphere.
const double density = std::exp(-.5) / std::pow(2 * std::numbers::pi, 1.5);

/// @brief Require fractional agreement for a nonzero expected value.
/// @param value Computed quantity.
/// @param reference Independent expected value.
/// @param tolerance Relative tolerance.
/// @return True for finite values within tolerance.
bool close(double value, double reference, double tolerance = 2e-8) {
    return std::abs(value - reference) <= std::abs(reference) * tolerance;
}

/// @brief Verify incoming drift, velocity dispersion and cross covariance separately.
void instantaneous_flux() {
    auto state = straight.epoch;
    const auto translation = instantaneous(state, {1.});
    CHECK(translation && close(translation->per_s, std::numbers::pi * density, 1e-12));
    CHECK(translation && translation->order >= 16 && translation->nodes > 0);
    CHECK(translation && close(translation->effective_fraction, 3. / 8., 1e-12));
    state.mean.velocity_mps = {0, 0, 0};
    const auto stationary = instantaneous(state, {1.});
    CHECK(stationary && stationary->per_s == 0 && !stationary->underflow);
    state.velocity_m2ps2 = identity;
    const auto thermal = instantaneous(state, {1.});
    CHECK(thermal && close(thermal->effective_fraction, 1., 1e-12));
    const auto area_density = 4 * std::numbers::pi * density;
    CHECK(thermal && close(thermal->per_s, area_density / std::sqrt(2 * std::numbers::pi), 1e-12));
    for (int i = 0; i < 3; ++i) {
        state.velocity_position_m2ps[i][i] = .2;
        state.velocity_m2ps2[i][i] = .29;
    }
    const auto correlated = instantaneous(state, {1.});
    const auto inward = .5 * std::exp(-.08) / std::sqrt(2 * std::numbers::pi) -
                        .1 * std::erfc(.4 / std::numbers::sqrt2);
    CHECK(correlated && close(correlated->per_s, area_density * inward, 1e-12));
}

/// @brief Check the CARA eigenvalue floor against a rotated matrix with known principal axes.
void orbital_floor() {
    Gaussian state = straight.epoch;
    state.position_m2 = {{{1., 1., 0.}, {1., 1., 0.}, {0., 0., -.25}}};
    state.velocity_m2ps2 = identity;
    Remediation evidence;
    CHECK(!condition_orbital(state, {1.}, Conditioning::strict, evidence));
    const auto flow = condition_orbital(state, {1.}, Conditioning::cara, evidence);
    CHECK(flow && evidence.clipped == 2 && evidence.minimum_eigenvalue_m2 == -.25 &&
          evidence.floor_m2 == 1e-8);
    if (!flow) return;
    CHECK(close(flow->position_m2[0][0], 1. + .5e-8, 1.e-14));
    CHECK(close(flow->position_m2[0][1], 1. - .5e-8, 1.e-14));
    CHECK(close(flow->position_m2[2][2], 1.e-8, 1.e-14));
    CHECK(state.position_m2[2][2] == -.25 && state.position_m2[0][1] == 1.);
    CHECK(flow->residual_m2ps2 == identity);
    state.velocity_m2ps2[0][0] = std::numeric_limits<double>::quiet_NaN();
    CHECK(!condition_orbital(state, {1.}, Conditioning::cara, evidence));

    // The narrow X marginal integrates to a one-dimensional Gaussian CDF difference.
    state = Gaussian{{}, identity, {}, identity};
    state.position_m2[0][0] = 0.;
    Remediation narrow;
    const auto rate = instantaneous_orbital(state, {1.}, {}, Conditioning::cara, narrow);
    const double expected = std::exp(-.5) / std::sqrt(2. * std::numbers::pi * (1. - 1.e-8));
    CHECK(rate && !rate->underflow && close(rate->per_s, expected, 1.e-11));
    CHECK(narrow.clipped == 1 && narrow.minimum_eigenvalue_m2 == 0.);
}

/// @brief Verify the CARA radial limit and distinguish it from strict conditional drift.
void orbital_direction() {
    Gaussian state = straight.epoch;
    state.mean.velocity_mps = {};
    state.velocity_m2ps2 = identity;
    for (unsigned k = 0; k < 3; ++k)
        state.velocity_position_m2ps[k][k] = -1.;
    Remediation evidence;
    const auto strict = instantaneous_orbital(state, {1.}, {}, Conditioning::strict, evidence);
    CHECK(strict && close(strict->per_s, 4. * std::numbers::pi * density, 1.e-12));
    const auto zero = instantaneous_orbital(state, {1.}, {}, Conditioning::cara, evidence);
    CHECK(zero && zero->per_s == 0. && !zero->underflow);
    CHECK(evidence.nonpositive_directions > 0 && !evidence.negative_directions);
    state.velocity_m2ps2 = {};
    state.mean.velocity_mps = {1., 0., 0.};
    CHECK(!instantaneous_orbital(state, {1.}, {}, Conditioning::strict, evidence));
    const auto inward = instantaneous_orbital(state, {1.}, {}, Conditioning::cara, evidence);
    CHECK(inward && close(inward->per_s, std::numbers::pi * density, 1.e-12));
    CHECK(evidence.negative_directions > 0);
    const auto raw = condition_orbital(state, {1.}, Conditioning::cara, evidence);
    CHECK(raw && raw->residual_m2ps2[0][0] == -1. && state.velocity_m2ps2 == Covariance3{});
    // Q2 = diag(-1,-1,1) has positive variance on the two polar caps only.
    // Integrate sqrt(2 z^2 - 1) from 1/sqrt(2) through 1 for the cap contribution.
    state = Gaussian{{}, identity};
    // A skew cross block contributes no radial drift.
    state.velocity_position_m2ps[0][1] = -1.;
    state.velocity_position_m2ps[1][0] = 1.;
    state.velocity_m2ps2[2][2] = 1.;
    Remediation mixed;
    const auto caps = instantaneous_orbital(state, {1.}, {}, Conditioning::cara, mixed);
    const double integral = .5 * (1. - std::acosh(std::numbers::sqrt2) / std::numbers::sqrt2);
    CHECK(caps &&
          close(caps->per_s, density * std::sqrt(8. * std::numbers::pi) * integral, 1.e-10));
    CHECK(caps && mixed.negative_directions > 0 && mixed.negative_directions < caps->nodes);

    // A fast drift transverse to the caps introduces a second integration
    // boundary. At every direction the speed differs from the zero-noise
    // value by at most sigma/sqrt(2*pi), giving this bound on the sphere.
    constexpr double sigma = 1.e-10;
    state.mean.velocity_mps[0] = 1.;
    state.velocity_position_m2ps[0][1] = -sigma;
    state.velocity_position_m2ps[1][0] = sigma;
    state.velocity_m2ps2[2][2] = sigma * sigma;
    Remediation crossing;
    const auto fast = instantaneous_orbital(state, {1.}, {}, Conditioning::cara, crossing);
    CHECK(fast && close(fast->per_s, std::numbers::pi * density, 2. * sigma));
    CHECK(fast && crossing.negative_directions > 0 && crossing.negative_directions < fast->nodes);

    // A small positive velocity eigenvalue survives conditioning even when
    // the ordinary Cholesky pivot test would reject it. The two transverse
    // components increase E[|v|] by at most 1e-15 here (Jensen's inequality).
    state = straight.epoch;
    state.velocity_m2ps2 = {{{1.e-37, 0., 0.}, {0., 1.e-15, 0.}, {0., 0., 1.e-15}}};
    Remediation narrow;
    const auto drift = instantaneous_orbital(state, {1.}, {}, Conditioning::cara, narrow);
    CHECK(drift && close(drift->per_s, std::numbers::pi * density, 2.e-12));
    CHECK(narrow.nonpositive_directions == 0 && narrow.negative_directions == 0);

    // All angular evaluations have exactly zero dispersion along this path.
    Remediation path_diagnostics;
    const Path path = [&](double t) {
        auto sample = straight.epoch;
        sample.mean.position_m[0] = t;
        return condition_orbital(sample, {1.}, Conditioning::cara, path_diagnostics);
    };
    const auto history = integrate(path, {-.5, .5}, {1.}, {.max_step_s = .25});
    CHECK(history && close(history->evidence.nc, .11848681680687017165965));
    CHECK(history && history->quality.nonpositive_directions == history->nodes &&
          !history->quality.negative_directions);
    CHECK(history && path_diagnostics.evaluations == history->quality.evaluations);
}

/// @brief Compare thin angular transitions with an independent noncentral Maxwell mean.
/// @details For an isotropic position law the integrated flux is the cross section times
/// the density on the sphere times the expected magnitude of the velocity.
void thin_transition() {
    for (double sigma : {.00001, .001, .01, .04}) {
        auto g = straight.epoch;
        for (int i = 0; i < 3; ++i)
            g.velocity_m2ps2[i][i] = sigma * sigma;
        const auto rate = instantaneous(g, {1.}, {.relative_tolerance = 1e-9, .max_order = 128});
        const double mean =
            (1. + sigma * sigma) * std::erf(1. / (std::numbers::sqrt2 * sigma)) +
            std::sqrt(2. / std::numbers::pi) * sigma * std::exp(-.5 / (sigma * sigma));
        CHECK(rate && close(rate->per_s, std::numbers::pi * density * mean, 2e-11));
    }
}

/// @brief Test analytic elimination of time for a single isolated pass.
void reduction() {
    const auto radial = hall_2d(straight, {1.}, {}, Probability::single_entry);
    CHECK(radial && close(radial->evidence.nc, disk_mass, 1e-11));
    CHECK(radial && radial->evidence.pc == radial->evidence.nc);
    CHECK(radial && radial->mean_time_s < 0 && radial->sigma_time_s > 1.);
    auto offset = straight;
    offset.epoch.mean.position_m = {25, 3, -1};
    offset.epoch.mean.velocity_mps = {-10, 0, 0};
    offset.epoch.position_m2 = {{{9., 0., 0.}, {0., 4., .5}, {0., .5, 1.}}};
    const auto full = hall_2d(offset, {1.5});
    CHECK(full && !full->evidence.pc && close(full->evidence.nc, .09191080184716927415, 1e-10));
    CHECK(full && full->mean_time_s > 2.35 && full->mean_time_s < 2.5 && full->sigma_time_s > .3);
    offset.epoch.mean.velocity_mps = {};
    const auto flat = hall_2d(offset, {1.5});
    CHECK(!flat && flat.error() == Error::nonpositive_curvature);
}

/// @brief Compare finite time windows to a separate bivariate Taylor expansion.
void finite_window() {
    Options options{
        .max_step_s = .25, .relative_tolerance = 1e-8, .probability = Probability::single_entry};
    const auto finite = integrate(straight, {-.5, .5}, {1.}, options);
    CHECK(finite && close(finite->evidence.nc, .11848681680687017165965));
    CHECK(finite && finite->evidence.pc == finite->evidence.nc && finite->refinements >= 2);
    CHECK(finite && finite->samples.front().time_s == -.5 && finite->samples.back().time_s == .5);
    CHECK(finite && finite->peaks.size() == 1 && finite->peaks.front().boundary);
    const auto full = integrate(straight, {-10., 10.}, {1.}, options);
    CHECK(full && close(full->evidence.nc, disk_mass));
    CHECK(full && full->peaks.size() == 1 && !full->peaks.front().boundary);
    if (full) {
        for (std::size_t i = 1; i < full->samples.size(); ++i)
            CHECK(full->samples[i].time_s > full->samples[i - 1].time_s);
        if (!full->peaks.empty()) {
            const auto peak = full->peaks.front();
            CHECK(peak.time_s > -.8 && peak.time_s < -.6 &&
                  peak.per_s > std::numbers::pi * density);
            CHECK(peak.left_s <= peak.time_s && peak.time_s <= peak.right_s);
        }
    }
}

/// @brief A turning trajectory traverses the same line twice and gives two rate maxima.
void repeated_passes() {
    Arc turn = straight;
    turn.epoch.mean = {{-12.5, 0, 0}, {0, 0, 0}};
    turn.acceleration_mps2 = {1, 0, 0};
    const auto result =
        integrate(turn, {-8, 8}, {2.}, {.max_step_s = .1, .probability = Probability::poisson});
    const double nc = -2 * std::expm1(-2.);
    CHECK(result && close(result->evidence.nc, nc, 2e-7));
    CHECK(result && result->evidence.nc > 1. && result->evidence.pc_upper == 1.);
    CHECK(result && result->evidence.pc && close(*result->evidence.pc, -std::expm1(-nc), 2e-7));
    CHECK(result && result->peaks.size() == 2);
    if (result && result->peaks.size() == 2)
        CHECK(result->peaks[0].time_s < 0 && result->peaks[1].time_s > 0);
    const auto unsupported = integrate(
        turn, {-8, 8}, {2.}, {.max_step_s = .25, .probability = Probability::single_entry});
    CHECK(unsupported && !unsupported->evidence.pc && unsupported->evidence.nc > 1.);
}

/// @brief Validate changing position dispersion and conditional mean after ballistic drift.
void dispersing() {
    Arc thermal = straight;
    thermal.epoch.mean.velocity_mps = {};
    thermal.epoch.velocity_m2ps2 = identity;
    const auto flow = state_at(thermal, 1.);
    CHECK(flow && flow->position_m2[0][0] == 2. && flow->velocity_position_m2ps[0][0] == 1. &&
          close(flow->residual_m2ps2[0][0], .5));
    const auto conditional = condition(thermal.epoch);
    CHECK(conditional && conditional->residual_m2ps2 == identity);
    const auto reduced = hall_2d(thermal, {1.});
    CHECK(reduced && close(reduced->evidence.nc, 4 * std::numbers::pi * density / std::sqrt(2.)));
    CHECK(reduced && reduced->mean_time_s == 0. && close(reduced->sigma_time_s, 1 / std::sqrt(2.)));
    const auto broad = hall_2d(thermal, {2.});
    CHECK(!broad && broad.error() == Error::nonpositive_curvature);
    const auto result = integrate(thermal, {-1., 1.}, {1.}, {.max_step_s = .25});
    CHECK(result && !result->evidence.pc && result->evidence.nc > 0 &&
          result->evidence.nc < disk_mass);
    if (!result) return;
    // At t=1 the covariance is 2I, conditional radial speed is N(.5,.5).
    const double inward = .5 * std::exp(-.25) / std::sqrt(std::numbers::pi) - .25 * std::erfc(.5);
    const auto expected = std::exp(-.25) * inward / std::sqrt(4 * std::numbers::pi);
    CHECK(close(result->samples.back().rate.per_s, expected));
}

/// @brief A deterministic outward dilation of the initial cloud produces no inward entries.
void expanding() {
    Arc state = straight;
    state.epoch.mean.velocity_mps = {};
    state.epoch.velocity_m2ps2 = identity;
    state.epoch.velocity_position_m2ps = identity;
    const auto result = instantaneous(state.epoch, {1.});
    CHECK(result && result->per_s == 0 && !result->underflow);
    auto narrow = straight;
    narrow.epoch.mean.position_m = {-100., 0., 0.};
    const auto unresolved = instantaneous(narrow.epoch, {100.});
    CHECK(!unresolved && unresolved.error() == Error::surface_convergence);
}

/// @brief Require explicit budget, covariance, numerical and model errors.
void invalid() {
    auto bad = straight.epoch;
    bad.position_m2[0][1] = .25;
    CHECK(!instantaneous(bad, {1.}));
    bad = straight.epoch;
    bad.velocity_position_m2ps = identity;
    CHECK(!instantaneous(bad, {1.}));
    CHECK(!state_at(Arc{bad}, 1.));
    CHECK(!valid(Options{}));
    CHECK(valid(Options{.max_step_s = .1}));
    bad = straight.epoch;
    bad.position_m2[1][1] = 0;
    CHECK(!instantaneous(bad, {1.}));
    CHECK(!instantaneous(straight.epoch, {0.}));
    CHECK(!instantaneous(straight.epoch, {std::numeric_limits<double>::infinity()}));
    CHECK(!integrate(straight, {1., 1.}, {1.}, {.max_step_s = .1}));
    CHECK(!integrate(straight, {-1., 1.}, {1.}, {}));
    CHECK(!integrate(straight, {-1., 1.}, {1.},
                     {.max_step_s = .1, .probability = static_cast<Probability>(255)}));
    const auto nodes = integrate(straight, {-1., 1.}, {1.}, {.max_step_s = .2, .max_nodes = 20});
    CHECK(!nodes && nodes.error() == Error::work_limit);
    const auto steps = integrate(straight, {-1., 1.}, {1.}, {.max_step_s = .2, .max_samples = 10});
    CHECK(!steps && steps.error() == Error::work_limit);
    const auto time =
        integrate(straight, {-1., 1.}, {1.}, {.max_step_s = .1, .max_refinements = 1});
    CHECK(!time && time.error() == Error::time_convergence);
    const auto surface = instantaneous(straight.epoch, {1.}, {.max_order = 8});
    CHECK(!surface && surface.error() == Error::surface_convergence);
    auto far = straight;
    far.epoch.mean.position_m[1] = 1000;
    const auto remote = integrate(far, {-1., 1.}, {1.}, {.max_step_s = .25});
    CHECK(!remote && remote.error() == Error::numerical_range);
}
/// @brief Compare an aliased periodic callback to a scalar chord integral.
void aliasing() {
    // Conditional on transverse radius r, the entry point is displaced by
    // u = sqrt(1-r^2). Each of the eight half cycles sweeps the same chord.
    const auto integrand = [](double u) {
        return 4. * u * std::exp((u * u - 1.) / 2.) *
               (std::erf((2. + u) / std::numbers::sqrt2) +
                std::erf((2. - u) / std::numbers::sqrt2));
    };
    constexpr int n = 4096;
    double integral = integrand(0.) + integrand(1.);
    for (int i = 1; i < n; ++i)
        integral += (i % 2 ? 4. : 2.) * integrand(double(i) / n);
    const double reference = integral / (3 * n);
    CHECK(std::abs(reference - 2.812124826642) < 1.e-12);
    const auto path = [](double t) {
        // Supply exact zero velocity at each mathematical extremum.
        const auto phase = std::remainder(t, 200.);
        const auto angle = std::numbers::pi * phase / 100.;
        const double speed =
            std::abs(phase) == 100. ? 0. : -std::numbers::pi * std::sin(angle) / 50.;
        return Flow{{{2. * std::cos(angle), 0., 0.}, {speed, 0., 0.}}, identity};
    };
    const auto coarse = integrate(path, {0., 800.}, {1.}, {.max_step_s = 400.});
    CHECK(coarse && coarse->quality.converged && !coarse->quality.numerical);
    CHECK(coarse && coarse->quality.evaluations == coarse->samples.size() + coarse->probes);
    if (coarse)
        std::printf("f7.alias coarse nodes=%zu Nc=%.15g delta=%.15g reference=%.15g\n",
                    coarse->samples.size(), coarse->evidence.nc, coarse->refinement_delta,
                    reference);
    for (double step : {5., 2.5}) {
        for (double offset : {0., 25.}) {
            const auto r = integrate(path, {offset, offset + 800.}, {1.}, {.max_step_s = step});
            CHECK(r && r->evidence.nc >= 1.58998434479 &&
                  std::abs(r->evidence.nc - 2.812124826642) <= 5.e-7);
            CHECK(r && !r->quality.numerical && r->quality.converged && !r->evidence.pc);
            if (r)
                std::printf("f7.alias step=%.2g offset=%.2g Nc=%.15g\n", step, offset,
                            r->evidence.nc);
        }
    }
}
/// @brief Verify supported splits, independent variation data and hidden gaps.
void supported() {
    const auto fixed = [](double) { return Flow{{}, identity, {}, identity}; };
    constexpr Variation bounds{0., 1.e-12};
    const std::array pieces{Piece{{0., 1.}, fixed, bounds}, Piece{{1., 2.}, fixed, bounds}};
    Options settings{.max_step_s = .5};
    const auto r = integrate_supported(pieces, {0., 2.}, {1.}, settings);
    const double reference = 2. * std::exp(-.5) / std::numbers::pi;
    CHECK(r && r->total && r->cells.size() == 2 && r->numerical && r->numerical->low < reference &&
          r->numerical->high > reference);
    CHECK(r && r->numerical && r->numerical->high - r->numerical->low < 1.e-10);
    auto changed = pieces;
    changed[0].variation.reset();
    const auto unknown = integrate_supported(changed, {0., 2.}, {1.}, settings);
    CHECK(unknown && unknown->total && !unknown->numerical);
    changed[0].window.end_s = .999;
    changed[1].window.begin_s = 1.001;
    const auto missing = integrate_supported(changed, {0., 2.}, {1.}, settings);
    CHECK(missing && !missing->total && !missing->numerical && missing->cells.size() == 3 &&
          missing->cells[1].unsupported && missing->cells[0].history && missing->cells[2].history);
    // A distinct fast inward passage occupies only the interval omitted above.
    const auto crossing = [](double t) {
        return Flow{{{10000. * (t - 1.), 0., 0.}, {10000., 0., 0.}}, identity};
    };
    const std::array filled{changed[0], Piece{{.999, 1.001}, crossing}, changed[1]};
    const auto narrow = integrate_supported(filled, {0., 2.}, {1.}, settings);
    CHECK(narrow && narrow->total && narrow->cells.size() == 3 && !narrow->numerical &&
          narrow->cells[1].history &&
          std::abs(narrow->cells[1].history->evidence.nc - disk_mass) < 1.e-7);
    settings.max_samples = 10;
    const auto budget = integrate_supported(pieces, {0., 2.}, {1.}, settings);
    CHECK(budget && !budget->total && !budget->numerical && budget->cells[0].history &&
          budget->cells[1].error == Error::work_limit);
    // A provider rejection consumes one call. The remaining nine cover the next piece.
    auto interrupted = pieces;
    interrupted[0].path = [](double) -> std::expected<Flow, Error> {
        return std::unexpected(Error::covariance);
    };
    const auto partial = integrate_supported(interrupted, {0., 2.}, {1.}, settings);
    CHECK(partial && !partial->total && !partial->numerical &&
          partial->cells[0].error == Error::covariance && partial->cells[1].history);
    settings.max_samples = 9;
    const auto shortfall = integrate_supported(interrupted, {0., 2.}, {1.}, settings);
    CHECK(shortfall && !shortfall->total && shortfall->cells[0].error == Error::covariance &&
          shortfall->cells[1].error == Error::work_limit);
    CHECK(partial && partial->cells[0].work.samples == 1 && !partial->cells[0].work.nodes &&
          partial->cells[1].work.samples == 9 && partial->cells[1].work.nodes > 0);
    CHECK(shortfall && shortfall->cells[1].work.samples == 5 && !shortfall->omitted_upper);
    CHECK(r && r->omitted_upper == 0. && r->cells[0].history &&
          r->cells[0].work.angular_delta == r->cells[0].history->quality.angular_delta &&
          r->cells[0].work.time_delta == r->cells[0].history->refinement_delta &&
          r->cells[0].work.refinements == r->cells[0].history->refinements &&
          r->cells[0].work.nodes == r->cells[0].history->nodes);
    CHECK(missing && !missing->omitted_upper);
    // A failed rule spends its entire first order, prohibiting reuse on the next cell.
    settings.max_samples = 20;
    settings.max_nodes = 100;
    const auto limited = integrate_supported(pieces, {0., 2.}, {1.}, settings);
    CHECK(limited && limited->cells.size() == 2 && !limited->total && !limited->omitted_upper &&
          limited->cells[0].error == Error::work_limit &&
          limited->cells[1].error == Error::work_limit);
    CHECK(limited && limited->cells[0].work.nodes &&
          limited->cells[0].work.nodes + limited->cells[1].work.nodes <= settings.max_nodes);
    settings.max_nodes = 20'000'000;
    changed[0].variation = bounds;
    std::array omitted{Omission{{.999, 1.001}, 1.}};
    const auto enclosed = integrate_supported(changed, {0., 2.}, {1.}, settings, omitted);
    CHECK(enclosed && !enclosed->numerical && enclosed->supported_numerical &&
          enclosed->omitted_upper == 1. && !enclosed->total && enclosed->cells[1].unsupported &&
          enclosed->cells[1].omitted_upper == 1.);
    if (enclosed && enclosed->supported_numerical) {
        const double covered = reference * .999;
        CHECK(enclosed->supported_numerical->low <= covered &&
              covered <= enclosed->supported_numerical->high);
    }
    omitted[0].window.end_s = 1.;
    CHECK(!integrate_supported(changed, {0., 2.}, {1.}, settings, omitted));
    omitted[0] = Omission{{.999, 1.001}, -1.};
    CHECK(!integrate_supported(changed, {0., 2.}, {1.}, settings, omitted));
    omitted[0] = Omission{{.999, 1.001}, 1.};
    CHECK(!integrate_supported(pieces, {0., 2.}, {1.}, settings, omitted));
    // The sampled rates vary despite the claimed zero slope. Keep the estimate alone.
    const std::array conflict{Piece{{.999, 1.001}, crossing, bounds}};
    settings.max_samples = 8193;
    const auto inconsistent = integrate_supported(conflict, {.999, 1.001}, {1.}, settings);
    CHECK(inconsistent && inconsistent->total && !inconsistent->numerical &&
          inconsistent->cells[0].variation && !inconsistent->cells[0].history->quality.numerical);
    changed[1].window.begin_s = .9;
    CHECK(!integrate_supported(changed, {0., 2.}, {1.}, settings));

    // The tiny second omitted interval still raises the required upper bound.
    const std::array tails{Omission{{-1., 0.}, 1.}, Omission{{2., 3.}, 0x1p-60}};
    const auto sum = integrate_supported(pieces, {-1., 3.}, {1.}, settings, tails);
    CHECK(sum && sum->supported_numerical && !sum->numerical && !sum->total && sum->omitted_upper &&
          *sum->omitted_upper > 1.);
    const auto one =
        integrate_supported(pieces, {-1., 3.}, {1.}, settings, std::span(tails).first(1));
    CHECK(one && !one->omitted_upper && one->cells.front().omitted_upper == 1. &&
          !one->cells.back().omitted_upper);
    const std::array duplicate{tails[0], tails[0]};
    CHECK(!integrate_supported(pieces, {-1., 3.}, {1.}, settings, duplicate));
    const std::array reversed{tails[1], tails[0]};
    CHECK(!integrate_supported(pieces, {-1., 3.}, {1.}, settings, reversed));
}

/// @brief Verify the slope bound over the whole interval using a rotating Gaussian pair.
void variation() {
    // X = A cos(theta) + B sin(theta), with independent unit Gaussian vectors
    // and theta = t + t^2/2. Velocity is independent, with standard deviation 1+t.
    const auto changing = [](double t) {
        auto residual = identity;
        for (unsigned i = 0; i < 3; ++i)
            residual[i][i] = (1. + t) * (1. + t);
        return Flow{{}, identity, {}, residual};
    };
    const double slope = std::exp(-.5) / std::numbers::pi;
    std::array path{Piece{{0., 1.}, changing, Variation{.194, 1.e-12}}};
    const auto run = [&] { return integrate_supported(path, {0., 1.}, {1.}, {.max_step_s = .25}); };
    const auto measured = run();
    CHECK(measured && measured->total && measured->numerical &&
          measured->numerical->low <= 1.5 * slope && measured->numerical->high >= 1.5 * slope &&
          std::abs(measured->total->nc - 1.5 * slope) < 1.e-12);
    // Adjacent uncertainty intervals overlap, but no constant matches every node.
    path[0].variation = Variation{0., .05};
    const auto contradicted = run();
    CHECK(contradicted && contradicted->total && !contradicted->numerical &&
          !contradicted->supported_numerical && !contradicted->cells[0].history->quality.numerical);
}
} // namespace

/// @brief Run independent flux, count, time and limit checks.
/// @return Nonzero on failed expectations.
int main() {
    static_assert(error_name(Error::invalid_input) == "invalid_input" &&
                  error_name(Error::nonpositive_curvature) == "nonpositive_curvature" &&
                  error_name(Error::work_limit) == "work_limit");
    subcase("f7.alias", aliasing);
    subcase("f7.omissions", supported);
    subcase("f7.variation", variation);
    instantaneous_flux();
    orbital_floor();
    orbital_direction();
    thin_transition();
    reduction();
    finite_window();
    repeated_passes();
    dispersing();
    expanding();
    invalid();
    return finish();
}
