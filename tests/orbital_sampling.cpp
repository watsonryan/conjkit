/**
 * @file orbital_sampling.cpp
 * @brief Verify analytical orbits, continuous encounters and reproducible Gaussian studies.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/orbital_sampling.hpp>

#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <random>

namespace {
using namespace conjkit;
using namespace conjkit::orbital_sampling;

/// @brief Unit circular orbit with gravitational parameter 1 m³/s².
constexpr CartesianState circle{{1., 0., 0.}, {0., 1., 0.}};

/// @brief Check signed propagation, several revolutions and an elliptical apocenter.
void elements() {
    constexpr double pi = std::numbers::pi;
    for (double t : {0., -pi / 2, pi / 2, 4 * pi + .7, -60 * pi - .17}) {
        const auto value = propagate(circle, 1., t);
        CHECK(value);
        if (!value) continue;
        CHECK(std::abs(value->position_m[0] - std::cos(t)) < 4e-14);
        CHECK(std::abs(value->position_m[1] - std::sin(t)) < 4e-14);
        CHECK(std::abs(value->velocity_mps[0] + std::sin(t)) < 4e-14);
        CHECK(std::abs(value->velocity_mps[1] - std::cos(t)) < 4e-14);
    }
    const CartesianState perigee{{1., 0., 0.}, {0., 0., std::sqrt(1.5)}};
    const auto apogee = propagate(perigee, 1., pi * std::sqrt(8.));
    CHECK(apogee && std::abs(apogee->position_m[0] + 3.) < 2e-14);
    CHECK(apogee && std::abs(apogee->velocity_mps[2] + std::sqrt(1.5) / 3.) < 2e-14);
    const CartesianState inclined{{6.8e6, 3.1e5, -2e5}, {1100., 6200., 4100.}};
    const auto future = propagate(inclined, 3.986004418e14, 7031.);
    CHECK(future);
    if (future) {
        const auto recovered = propagate(*future, 3.986004418e14, -7031.);
        CHECK(recovered);
        if (recovered)
            for (int i = 0; i < 3; ++i) {
                CHECK(std::abs(recovered->position_m[i] - inclined.position_m[i]) < 1e-5);
                CHECK(std::abs(recovered->velocity_mps[i] - inclined.velocity_mps[i]) < 1e-8);
            }
    }
    CHECK(propagate(circle, -1., 2.) == std::unexpected(Error::invalid_input));
    CHECK(propagate({{1, 0, 0}, {0, 2, 0}}, 1., 1.) == std::unexpected(Error::unsupported_orbit));
    CHECK(propagate({{1, 0, 0}, {1, 0, 0}}, 1., 1.) == std::unexpected(Error::unsupported_orbit));
    CHECK(!propagate(circle, 1., std::numeric_limits<double>::infinity()));
}

/// @brief Detect a brief contact between endpoints and reject a false chord intersection.
void continuous() {
    const double c = std::cos(.74), s = std::sin(.74);
    const Pair crossing{circle, CartesianState{{c, s, 0}, {s, -c, 0}}};
    Window window{1., -.1, .9, 1e-6, 0., 100};
    const auto hit = contact(crossing, window);
    CHECK(hit && hit->hit && hit->intervals > 1);
    window.max_intervals = 1;
    CHECK(contact(crossing, window) == std::unexpected(Error::unresolved_contact));
    window.max_intervals = 100;
    window.end_s = .3;
    const auto miss = contact(crossing, window);
    CHECK(miss && !miss->hit);
    window.begin_s = .37;
    window.end_s = .37;
    const auto point = contact(crossing, window);
    CHECK(point && point->hit);
    window = {1., 0., std::numbers::pi, .1, 0., 100};
    const Pair opposed{circle, CartesianState{{-1., 0., 0.}, {0., -1., 0.}}};
    const auto clear = contact(opposed, window);
    CHECK(clear && !clear->hit && clear->intervals > 1);
    const Pair tangent{circle, CartesianState{{1.25, 0., 0.}, {0., std::sqrt(.8), 0.}}};
    window = {1., -.2, .2, .25, 1e-10, 100};
    CHECK(contact(tangent, window) == std::unexpected(Error::unresolved_contact));
    window.radius_m = .25 + 1e-6;
    const auto overlap = contact(tangent, window);
    CHECK(overlap && overlap->hit);
    window.begin_s = 1.;
    CHECK(contact(tangent, window) == std::unexpected(Error::invalid_input));
}

/// @brief Recover a correlated joint state distribution and reject invalid matrices.
void factors() {
    Matrix covariance{};
    for (unsigned i = 0; i < 12; ++i)
        covariance[i][i] = 4.;
    covariance[0][9] = covariance[9][0] = 2.;
    const auto factor = cholesky(covariance);
    CHECK(factor && (*factor)[0][0] == 2. && (*factor)[9][0] == 1.);
    CHECK(factor && std::abs((*factor)[9][9] - std::sqrt(3.)) < 1e-15);
    covariance[9][0] = 4.;
    CHECK(cholesky(covariance) == std::unexpected(Error::covariance));
    covariance[0][9] = 4.;
    CHECK(cholesky(covariance) == std::unexpected(Error::covariance));
    covariance[0][9] = covariance[9][0] = std::numeric_limits<double>::denorm_min();
    CHECK(cholesky(covariance) == std::unexpected(Error::numerical_range));
}

/// @brief Construct a fixed-size Maxwell radial experiment in a one-instant window.
/// @return Position-noise-only study with a 1 mm radius and standard deviation.
Study experiment() {
    const CartesianState initial{{10., 0., 0.}, {0., 1., 0.}};
    Study study{{initial, initial},    {},   {10., 0., 0., .001, 0., 1},
                0x17afbead90bcd021ULL, 8192, .95};
    for (unsigned i = 6; i < 9; ++i)
        study.factor[i][i] = .001;
    return study;
}

/// @brief Compare with the Maxwell CDF and verify global-index partition invariance.
void statistics() {
    const auto study = experiment();
    const auto all = sample(study, 0, study.trials);
    const auto right = sample(study, 1000, study.trials - 1000);
    const auto left = sample(study, 0, 1000);
    CHECK(all && right && left);
    if (!all || !right || !left) return;
    CHECK(all->hits == left->hits + right->hits);
    const auto result = aggregate(study, std::array{*left, *right});
    CHECK(result && result->counts.hits == all->hits && result->counts.trials == study.trials);
    if (result) {
        const double exact =
            std::erf(std::sqrt(.5)) - std::sqrt(2 / std::numbers::pi) * std::exp(-.5);
        CHECK(std::abs(result->probability - exact) < .015);
        CHECK(result->limits.lower < result->probability &&
              result->limits.upper > result->probability);
    }
    CHECK(!aggregate(study, std::array{*right, *left}));
    CHECK(!aggregate(study, std::array{*left, *left}));
    CHECK(!aggregate(study, std::array{*left}));
    auto modified = *right;
    ++modified.study.seed;
    CHECK(!aggregate(study, std::array{*left, modified}));
    modified = *right;
    ++modified.study.window.max_intervals;
    CHECK(!aggregate(study, std::array{*left, modified}));
    modified = *right;
    modified.hits = modified.count + 1;
    CHECK(!aggregate(study, std::array{*left, modified}));
    CHECK(!sample(study, study.trials, 1));
    CHECK(!sample(study, 0, 0));
    CHECK(!draw(study, study.trials));
}

/// @brief Sample reflected trajectories whose y coordinates cross zero between the endpoints.
void moving_study() {
    const double c = std::cos(.37), s = std::sin(.37);
    const Pair mirror{CartesianState{{c, -s, 0}, {s, c, 0}}, CartesianState{{c, s, 0}, {s, -c, 0}}};
    Study study{mirror, {}, {1., 0., .7, 1e-6, 0., 128}, 17, 256, .95};
    study.factor[0][0] = study.factor[6][0] = .005;
    study.factor[4][1] = .002;
    study.factor[10][1] = -.002;
    const auto through = sample(study, 0, study.trials);
    CHECK(through && through->hits == study.trials);
    study.window.end_s = .1;
    const auto early = sample(study, 0, study.trials);
    CHECK(early && early->hits == 0);
    if (early) {
        const auto result = aggregate(study, std::array{*early});
        CHECK(result && result->probability == 0. && result->limits.upper > .01);
        CHECK(result && std::abs(result->limits.upper - (1 - std::pow(.05, 1. / 256))) < 1e-14);
    }
    study.window.end_s = .7;
    study.window.max_intervals = 1;
    const auto incomplete = sample(study, 100, 80);
    CHECK(!incomplete && incomplete.error().trial == 100);
    CHECK(!incomplete && std::get<Error>(incomplete.error().cause) == Error::unresolved_contact);
    study.window.max_intervals = 65536;
    const auto invalid = sample(study, 0, 1);
    CHECK(!invalid && !invalid.error().trial &&
          std::get<Error>(invalid.error().cause) == Error::work_limit);
}

/// @brief Build a planar circular state with gravitational parameter 1 m³/s².
/// @param r Orbit radius in meters.
/// @param angle Initial polar angle in radians.
/// @param sense Positive one for prograde or negative one for retrograde.
/// @return Inertial position and tangential velocity.
CartesianState circular(double r, double angle, double sense) {
    const double c = std::cos(angle), s = std::sin(angle);
    return {{r * c, r * s, 0.}, {-sense * s / std::sqrt(r), sense * c / std::sqrt(r), 0.}};
}

/// @brief Cross-check 5000 continuous searches against exact-angle circular geometry.
void circular_sweep() {
    std::mt19937_64 random(42);
    constexpr double turn = 2 * std::numbers::pi;
    const auto variate = [&random]() { return double(random() >> 11) * 0x1p-53; };
    unsigned hits = 0;
    for (int n = 0; n < 5000; ++n) {
        const double a = .7 + 1.8 * variate(), b = .7 + 1.8 * variate();
        const double u = turn * variate(), v = turn * variate(), sense = variate() > .5 ? 1. : -1.;
        const double start = 6 * (variate() - .5), stop = start + 5 * variate(),
                     radius = 2 * variate();
        const Pair pair{circular(a, u, 1.), circular(b, v, sense)};
        const double rate = 1 / std::pow(a, 1.5) - sense / std::pow(b, 1.5);
        double low = u - v + start * rate, high = u - v + stop * rate;
        if (high < low) std::swap(low, high);
        // Closest longitude occurs at alignment or at an endpoint.
        const double separation_angle = std::ceil(low / turn) <= std::floor(high / turn)
                                            ? 0.
                                            : std::min(std::abs(std::remainder(low, turn)),
                                                       std::abs(std::remainder(high, turn)));
        const double minimum =
            std::hypot(a - b, 2 * std::sqrt(a * b) * std::sin(separation_angle / 2));
        const auto outcome = contact(pair, {1., start, stop, radius, 0., 1024});
        CHECK(outcome && outcome->hit == (minimum <= radius));
        if (outcome && outcome->hit) ++hits;
    }
    CHECK(hits > 0 && hits < 5000);
}

/// @brief Verify exact shared loadings and preservation of the first failed trial index.
void correlated_and_failed() {
    auto study = experiment();
    for (unsigned i = 0; i < 6; ++i) {
        study.factor[i][i] = .001;
        study.factor[i + 6] = {};
        study.factor[i + 6][i] = .001;
    }
    const auto shared = draw(study, 17);
    CHECK(shared && (*shared)[0].position_m == (*shared)[1].position_m);
    CHECK(shared && (*shared)[0].velocity_mps == (*shared)[1].velocity_mps);
    const auto repeat = draw(study, 17);
    CHECK(repeat && shared && (*repeat)[0].position_m == (*shared)[0].position_m);
    const auto shard = sample(study, 100, 100);
    CHECK(shard && shard->hits == 100);
    study.window = {10., 0., 1., .001, 0., 64};
    study.factor[9][0] = 1e8;
    const auto failed = sample(study, 10, 5);
    CHECK(!failed && failed.error().trial == 10);
    study.factor[9][0] = std::numeric_limits<double>::quiet_NaN();
    CHECK(!sample(study, 10, 5));
}
} // namespace

/// @brief Run the analytical, dynamical and statistical checks.
/// @return Zero if every check passed.
int main() {
    elements();
    continuous();
    factors();
    statistics();
    moving_study();
    circular_sweep();
    correlated_and_failed();
    return finish();
}
