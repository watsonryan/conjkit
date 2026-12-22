/**
 * @file credibility.cpp
 * @brief Verify disk and spherical credibility, velocity conditioning and sampled extrema.
 * @author Watson
 */
#include <conjkit/credibility.hpp>
#include "reporting/check.hpp"

#include <array>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::credibility;

/// @brief Unit covariance in three dimensions.
constexpr Covariance3 identity{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
/// @brief Isotropic test distribution with inward mean motion at the nearest sphere point.
constexpr rates::Gaussian approach{{{3, 0, 0}, {-2, 0, 0}}, identity, {}, identity};

/// @brief Check the secular solve against radial and constructed oblique optima.
void planar() {
    const auto radial = disk({{3., 4.}, 4., 0., 4.}, {1.});
    CHECK(radial && std::abs(radial->minimum_squared - 4.) < 1e-12 &&
          std::abs(radial->uc - std::exp(-2.)) < 1e-13);
    CHECK(radial && std::abs(radial->nearest_m[0] - .6) < 1e-14 &&
          std::abs(radial->nearest_m[1] - .8) < 1e-14);
    for (const auto x : {0., 1.}) {
        const auto inside = disk({{x, 0.}, 4., .5, 1.}, {1.});
        CHECK(inside && inside->uc == 1. && inside->minimum_squared == 0. &&
              inside->iterations == 0);
    }
    // x=(.6,.8), A=[[4,.5],[.5,1]], mean=x+2Ax=(6.2,3).
    // The squared distance is 4*x^T A x=10.24.
    for (const auto scale : {1.e-100, 1., 1.e100}) {
        const double q = scale * scale;
        const auto oblique = disk({{6.2 * scale, 3 * scale}, 4 * q, .5 * q, q}, {scale});
        CHECK(oblique && std::abs(oblique->minimum_squared - 10.24) < 1e-12);
        CHECK(oblique && std::abs(oblique->nearest_m[0] / scale - .6) < 1e-13 &&
              std::abs(oblique->nearest_m[1] / scale - .8) < 1e-13);
        CHECK(oblique && oblique->iterations > 0 && oblique->radius_residual < 1e-12);
    }
    CHECK(!disk({{0., 0.}, 1., 1., 1.}, {1.}));
    const double epsilon = std::numeric_limits<double>::epsilon();
    const auto tangent = disk({{1. + epsilon, 0.}, epsilon * epsilon, 0., epsilon * epsilon}, {1.});
    CHECK(tangent && std::abs(tangent->minimum_squared - 1.) < 1.e-12);
    const auto shallow =
        disk({{1., std::sqrt(epsilon)}, epsilon * epsilon, 0., epsilon * epsilon}, {1.});
    CHECK(shallow && std::abs(shallow->minimum_squared - .25) < 1.e-12);
    CHECK(!disk({{1., 0.}, 1., 0., 1.}, {0.}));
    const auto limited = disk({{6.2, 3.}, 4., .5, 1.}, {1.}, 1);
    CHECK(!limited && limited.error() == Error::no_convergence);
}

/// @brief Exercise radial penalty regimes with analytic spherical optima.
void spherical() {
    auto state = approach;
    const auto inward = sphere(state, {1.});
    CHECK(inward && std::abs(inward->minimum_squared - 4.) < 1e-9);
    CHECK(inward && std::abs(inward->uc - std::exp(-2.)) < 1e-10 && inward->velocity_penalty == 0);
    state.mean.velocity_mps = {2, 0, 0};
    // Objective 10-6x+4 max(0,x)^2 attains its minimum at x=.75.
    const auto outgoing = sphere(state, {1.});
    CHECK(outgoing && std::abs(outgoing->minimum_squared - 7.75) < 1e-7);
    CHECK(outgoing && std::abs(outgoing->normal[0] - .75) < 1e-4);
    CHECK(outgoing && outgoing->residual <= 1e-8 && outgoing->velocity_penalty > 0);
    state.velocity_m2ps2 = {};
    const auto deterministic = sphere(state, {1.});
    CHECK(deterministic && std::abs(deterministic->minimum_squared - 10.) < 1e-8);
    CHECK(deterministic && deterministic->normal[0] <= 0.);
    state.mean = {{0, 0, 0}, {0, 0, 0}};
    state.velocity_position_m2ps = identity;
    state.velocity_m2ps2 = identity;
    for (int i = 0; i < 3; ++i)
        state.velocity_m2ps2[i][i] = 2.;
    const auto coupled = sphere(state, {1.});
    CHECK(coupled && std::abs(coupled->minimum_squared - 2.) < 1e-8 &&
          std::abs(coupled->velocity_penalty - 1.) < 1e-8);
    state.velocity_m2ps2 = identity;
    CHECK(!sphere(state, {1.}));
}

/// @brief Compare a rotated, anisotropic problem to its known gradient condition.
void anisotropic() {
    auto state = approach;
    state.position_m2 = {{{4., .5, 0.}, {.5, 1., 0.}, {0., 0., 2.}}};
    state.mean = {{6.2, 3., 0.}, {-3., -4., 0.}};
    const auto result = sphere(state, {1.});
    CHECK(result && std::abs(result->minimum_squared - 10.24) < 1e-7);
    CHECK(result && result->residual <= 1e-8 && result->cells >= 8);
    auto skew = state;
    skew.position_m2 = {{{1., 0., -.5}, {0., 2., 0.}, {-.5, 0., 4.}}};
    skew.mean = {{-3., 0., 6.2}, {4., 0., -3.}};
    const auto rotated = sphere(skew, {1.});
    CHECK(rotated && result && std::abs(rotated->uc - result->uc) < 1e-9);
    const auto limit = sphere(state, {1.}, {.max_cells = 8});
    CHECK(!limit && limit.error() == Error::no_convergence);
}

/// @brief Keep the full time sequence and identify the first tied maximum.
void history() {
    auto coincident = approach;
    coincident.mean.position_m = {1., 0., 0.};
    constexpr std::array times{0., 1., 2.};
    const std::array samples{Sample{0., approach}, Sample{1., coincident}, Sample{2., coincident}};
    const auto result = maximum(samples, {1.});
    CHECK(result && result->samples.size() == 3 && result->peak_index == 1 && result->max_uc == 1.);
    CHECK(result && result->times_s.size() == 3 && result->times_s.back() == 2.);
    CHECK(result && result->samples[0].uc < result->samples[1].uc && result->time_s == 1.);
    auto epoch = approach;
    epoch.velocity_m2ps2 = {};
    const auto linear = maximum(rates::Arc{epoch}, times, {1.});
    CHECK(linear && linear->max_uc == 1. && linear->time_s == 1.);
    CHECK(!maximum(rates::Arc{epoch}, std::array{1., 1.}, {1.}));
    CHECK(!maximum(samples, {1.}, {.max_samples = 2}));
    auto bad = samples;
    bad[1].state.position_m2[0][0] = -1.;
    CHECK(!maximum(bad, {1.}));
    CHECK(!maximum(std::span<const Sample>{}, {1.}));
}

/// @brief Exercise an off-grid optimum, boundary optimum, work limits and state failures.
void continuous() {
    // For x=3+(t-3/8)^2, the minimum distance is 2 at t=3/8. The
    // velocity penalty vanishes there and is nonnegative elsewhere.
    const Path curved = [](double t) -> std::expected<rates::Gaussian, Error> {
        auto q = approach;
        const double u = t - .375;
        q.mean.position_m[0] = 3. + u * u;
        q.mean.velocity_mps[0] = 2. * u;
        return q;
    };
    const std::array times{-1., 0., 1.};
    auto result = peak(curved, times, {1.});
    CHECK(result && std::abs(result->time_s - .375) < 1.e-6);
    CHECK(result && std::abs(result->sample.uc / std::exp(-2.) - 1.) < 1.e-12);
    CHECK(result && result->evaluations > 3 && result->sample.uc > result->grid.max_uc);
    const auto boundary = peak(curved, std::array{-1., -.5, 0.}, {1.});
    CHECK(boundary && boundary->time_s == 0. && boundary->boundary);
    auto limited = peak(curved, times, {1.}, {.spatial = {.max_samples = 4}});
    CHECK(!limited && limited.error() == Error::sample_limit);
    CHECK(!peak(curved, std::array{0., 0., 1.}, {1.}));
    CHECK(!peak(curved, times, {1.}, {.time_tolerance_s = 0.}));
    CHECK(!peak({}, times, {1.}));
    const auto fail = peak(
        [](double) -> std::expected<rates::Gaussian, Error> {
            return std::unexpected(Error::state_failure);
        },
        times, {1.});
    CHECK(!fail && fail.error() == Error::state_failure);
}
/// @brief Reject malformed state, missing estimates and underflow.
void invalid() {
    auto bad = approach;
    bad.position_m2[0][1] = .3;
    CHECK(!sphere(bad, {1.}));
    bad = approach;
    bad.velocity_m2ps2[1][1] = -1.;
    CHECK(!sphere(bad, {1.}));
    CHECK(!sphere(approach, {std::numeric_limits<double>::quiet_NaN()}));
    CHECK(!sphere(approach, {1.}, {.tolerance = 0.}));
    CHECK(!disk({{100., 0.}, 1., 0., 1.}, {1.}));
    bad = approach;
    bad.mean.position_m = {100., 0., 0.};
    CHECK(!sphere(bad, {1.}));
}
} // namespace

/**
 * @brief Run plane, sphere and time-series credibility checks.
 * @return Nonzero on failure.
 */
int main() {
    planar();
    spherical();
    anisotropic();
    history();
    continuous();
    invalid();
    return finish();
}
