/**
 * @file hall.cpp
 * @brief Independent orbit, Gaussian mass and finite-window checks for the Hall methods.
 * @author Watson
 */
#include <conjkit/hall.hpp>
#include "reporting/check.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace {
using namespace conjkit;
using namespace conjkit::hall;

/// @brief Radius of the two circular test trajectories in meters.
constexpr double radius = 7e6;

/// @brief Counter-rotating circular trajectories meeting at the supplied epoch.
/// @return Two isotropic states whose short-encounter limit is an exact Rayleigh mass.
Encounter circular() {
    Encounter e{};
    const double speed = std::sqrt(e.mu_m3_s2 / radius);
    e.primary = {{radius, 0, 0}, {0, speed, 0}};
    e.secondary = {{radius, 0, 0}, {0, -speed, 0}};
    for (int i = 0; i < 6; ++i)
        e.primary_covariance[i][i] = e.secondary_covariance[i][i] = i < 3 ? 50. : 1e-5;
    e.radius_m = 5.;
    return e;
}

/// @brief Require a relative tolerance on a finite nonzero reference.
/// @param value Computed estimate.
/// @param reference Independent positive reference.
/// @param tolerance Fractional tolerance.
/// @return True when the estimate is within the stated tolerance.
bool close(double value, double reference, double tolerance = 1e-6) {
    return std::abs(value / reference - 1.) <= tolerance;
}

/// @brief Require agreement with a centered circular Gaussian disk in the fast limit.
void fast_limit() {
    const auto e = circular();
    const auto peak = overlap(e, 0);
    CHECK(peak && peak->mahalanobis2 < 1e-14);
    const auto plane = assess(e);
    CHECK(plane && plane->inaccurate < 1e-6);
    CHECK(plane && plane->upper && *plane->upper > 0 && *plane->upper <= 1.);
    const auto reduced = two_dimensional(e);
    const auto integrated = three_dimensional(e);
    IntegrationWork measured;
    const auto observed = three_dimensional_observed(e, {}, measured);
    CHECK(observed && integrated && observed->evidence.nc == integrated->evidence.nc);
    CHECK(observed && measured.window && measured.window->begin_s == observed->window.begin_s &&
          measured.window->end_s == observed->window.end_s && measured.domain &&
          measured.domain->begin_s <= measured.window->begin_s &&
          measured.window->end_s <= measured.domain->end_s);
    CHECK(observed && measured.work.samples == observed->samples.size() &&
          measured.work.nodes == observed->nodes && measured.work.angular_delta &&
          measured.work.time_delta == observed->refinement_delta &&
          measured.work.refinements == observed->refinements);
    const double expected = -std::expm1(-.125);
    CHECK(reduced && close(reduced->evidence.nc, expected, 2e-9));
    CHECK(reduced && reduced->refined && reduced->lebedev && reduced->plane_alternative);
    CHECK(reduced && reduced->plane_alternative &&
          close(*reduced->plane_alternative, expected, 1e-10));
    CHECK(reduced && reduced->lebedev && close(*reduced->lebedev, expected, .02));
    CHECK(reduced && reduced->method == Method::reduced_full && reduced->refinements >= 16);
    CHECK(integrated && close(integrated->evidence.nc, expected));
    CHECK(integrated && !integrated->samples.empty() && !integrated->evidence.pc);
    if (integrated) {
        CHECK(integrated->peaks.size() == 1);
        CHECK(integrated->nodes > 0 && integrated->refinements > 0);
        CHECK(integrated->effective_fraction > 0 && integrated->effective_fraction <= 1.);
        CHECK(integrated->refinement_delta < 1e-6 * integrated->evidence.nc);
        CHECK(integrated->mean_time_s < 0);
        CHECK(std::is_sorted(integrated->samples.begin(), integrated->samples.end(),
                             [](const auto& a, const auto& b) { return a.time_s < b.time_s; }));
    }
    const auto projected =
        two_dimensional(e, {.probability = rates::Probability::single_entry, .use_plane = true});
    CHECK(projected && projected->method == Method::reduced_plane &&
          projected->evidence.pc == projected->plane_alternative);
    const auto extended =
        three_dimensional(e, {.full_window = true, .probability = rates::Probability::poisson});
    CHECK(extended && extended->method == Method::extended);
    CHECK(extended && extended->evidence.pc &&
          close(*extended->evidence.pc, -std::expm1(-expected)));
    const double quarter_period = .5 * std::numbers::pi * radius / e.primary.velocity_mps[1];
    CHECK(extended && close(extended->window.end_s, quarter_period, 1e-12));
    CHECK(extended && close(-extended->window.begin_s, quarter_period, 1e-12));
}

/// @brief Check a truncated encounter using the analytic initial occupancy.
/// @details In the straight-line limit the imbalance between entries before and after
/// closest approach equals the Maxwell CDF of the separation at closest approach.
void finite_limits() {
    const auto e = circular();
    const double width = 150. / (2 * e.primary.velocity_mps[1]);
    const auto before = three_dimensional(e, {.window = rates::Window{-width, 0.}});
    const auto after = three_dimensional(e, {.window = rates::Window{0., width}});
    const double occupied = std::erf(.5 / std::numbers::sqrt2) -
                            std::sqrt(2. / std::numbers::pi) * .5 * std::exp(-.125);
    const double disk = -std::expm1(-.125);
    CHECK(before && close(before->evidence.nc, .5 * (disk + occupied)));
    CHECK(after && close(after->evidence.nc, .5 * (disk - occupied)));
    CHECK(before && before->window.end_s == 0 && after && after->window.begin_s == 0);
}

/// @brief Compare propagated covariance with the independent Hill-Clohessy-Wiltshire solution.
/// @details The nominal circular orbits meet at t. The rotating-frame reference includes
/// the initial angular transport of Cartesian error velocities.
void circular_variations() {
    auto e = circular();
    const double v = e.primary.velocity_mps[1], n = v / radius;
    for (double t : {-120., 120., 800.}) {
        const double c = std::cos(n * t), s = std::sin(n * t);
        e.primary = {{radius * c, -radius * s, 0}, {v * s, v * c, 0}};
        e.secondary = {{radius * c, radius * s, 0}, {v * s, -v * c, 0}};
        const auto value = overlap(e, t);
        CHECK(value && value->mahalanobis2 < 1e-14);
        if (!value) continue;
        const auto& g = value->state;
        const double radial =
            100 * ((2 - c) * (2 - c) + s * s) + 2e-5 * (s * s + 4 * (1 - c) * (1 - c)) / (n * n);
        const double normal = 100 * c * c + 2e-5 * s * s / (n * n);
        const double vertical_velocity = 100 * n * n * s * s + 2e-5 * c * c;
        const double correlation = c * s * (2e-5 / n - 100 * n);
        CHECK(close(g.position_m2[0][0], radial, 1e-10));
        CHECK(close(g.position_m2[2][2], normal, 1e-10));
        CHECK(close(g.velocity_m2ps2[2][2], vertical_velocity, 1e-10));
        CHECK(close(g.velocity_position_m2ps[2][2], correlation, 1e-10));
    }
}

/// @brief Check the joint factor and a nonsymmetric inter-object cross block.
void dependence() {
    auto e = circular();
    for (int i = 0; i < 3; ++i)
        e.cross_covariance[i][i] = 25.;
    e.cross_covariance[3][1] = .003;
    e.cross_covariance[1][3] = .001;
    const auto state = overlap(e, 0.);
    CHECK(state && close(state->state.position_m2[0][0], 50., 1e-11));
    CHECK(state && close(state->state.velocity_position_m2ps[0][1], -.004, 1e-10));
    const auto result = two_dimensional(e);
    CHECK(result && close(result->evidence.nc, -std::expm1(-.25), 1e-6));
    auto swapped = e;
    std::swap(swapped.primary, swapped.secondary);
    std::swap(swapped.cross_covariance[3][1], swapped.cross_covariance[1][3]);
    const auto reverse = two_dimensional(swapped);
    CHECK(result && reverse && close(result->evidence.nc, reverse->evidence.nc, 1e-8));
    e.cross_covariance[0][0] = 51.;
    const auto inconsistent = overlap(e, 0.);
    CHECK(!inconsistent && inconsistent.error() == Error::covariance);
}

/// @brief Check that the shared error enters the coincidence solve as well as the final covariance.
/// @details At the target both orbits are circular at the same radius R and speed V.
/// Write t for mean motion divided by the target mean motion and f for the radial
/// eccentricity component. For w = 2(t - 1)/3 + f the radial perturbation is -R dw
/// and the tangential velocity perturbation is V (dw + df)/2 at the target.
/// The two w coordinates have covariance s² [[2, 1], [1, 4]] and
/// mean s [1, -3]. This mean is the covariance times the separation gradient
/// [1, -1] divided by s. Thus coincidence at the target satisfies the joint
/// minimum-distance equations exactly, with squared distance 4. Choosing the
/// center from separate object covariances violates these equations.
void joint_center() {
    auto e = circular();
    const double speed = e.primary.velocity_mps[1];
    constexpr double s = .002;
    /// @brief Differentiate r/R = (1-f) t^(-2/3) and v/V = t^(1/3) sqrt((1+f)/(1-f))
    /// at each nominal circle. The independent f coordinates have variance s².
    /// The returned vector gives the Cartesian response to a change of s in w at fixed f.
    const auto orbit = [&](CartesianState& state, Matrix6& covariance, double t, double variance) {
        const double v = speed * std::cbrt(t), r = radius / std::cbrt(t * t);
        state = {{r, 0., 0.}, {0., v, 0.}};
        const std::array<double, 6> w{-s * r / t, 0., 0., 0., .5 * s * v / t, 0.};
        const std::array<double, 6> f{-s * r - w[0], 0., 0., 0., s * v - w[4], 0.};
        for (int i : {0, 4})
            for (int j : {0, 4})
                covariance[i][j] = variance * w[i] * w[j] + f[i] * f[j];
        return w;
    };
    const auto a = orbit(e.primary, e.primary_covariance, 1. + 1.5 * s, 2.);
    const auto b = orbit(e.secondary, e.secondary_covariance, 1. - 4.5 * s, 4.);
    for (int i : {0, 4})
        for (int j : {0, 4})
            e.cross_covariance[i][j] = a[i] * b[j];
    const auto center = overlap(e, 0.);
    CHECK(center && close(center->mahalanobis2, 4., 1e-10));
    if (!center) return;
    const auto& g = center->state;
    CHECK(close(g.mean.position_m[0], 4. * s * radius, 1e-10));
    CHECK(close(g.position_m2[0][0], 4. * s * s * radius * radius, 1e-10));
    CHECK(close(g.mean.velocity_mps[1], -2. * s * speed, 1e-10));
    CHECK(close(g.velocity_position_m2ps[1][0], -2. * s * s * speed * radius, 1e-10));
}

/// @brief Resolve three separate conjunctions while preserving a raw count above one.
void repeated() {
    auto e = circular();
    e.radius_m = 15.;
    const double period = 2 * std::numbers::pi * radius / e.primary.velocity_mps[1];
    const auto result = three_dimensional(e, {.window = rates::Window{-.6 * period, .6 * period},
                                              .probability = rates::Probability::single_entry});
    CHECK(result && result->peaks.size() == 3);
    CHECK(result && result->evidence.nc > 1 && result->evidence.pc_upper == 1 &&
          !result->evidence.pc);
    if (result && result->peaks.size() == 3) {
        CHECK(close(result->peaks.front().time_s, -.5 * period, 1e-5));
        CHECK(close(result->peaks.back().time_s, .5 * period, 1e-5));
    }
}

/// @brief Resolve a second passage inside the first or last coarse survey interval.
/// @details Circular counter-rotating orbits coincide every half-period. Isolate the
/// two narrow passages independently and split the return exactly at coincidence.
void window_endpoints() {
    const auto e = circular();
    const double half = std::numbers::pi * radius / e.primary.velocity_mps[1];
    const auto central = three_dimensional(e, {.window = rates::Window{-1., 1.}});
    CHECK(central && central->peaks.size() == 1);
    if (!central) return;
    for (double sign : {-1., 1.}) {
        const auto measure = [&](double a, double b) {
            const auto w = sign > 0 ? rates::Window{a, b} : rates::Window{-b, -a};
            return three_dimensional(e, {.window = w});
        };
        const auto isolated = measure(half - 1., half + 1.);
        CHECK(isolated && isolated->peaks.size() == 1);
        if (!isolated) continue;
        const double expected = central->evidence.nc + isolated->evidence.nc;
        // Move the same return from the boundary cell into an interior cell.
        for (double margin : {1., 24.}) {
            const auto both = measure(-1., half + margin);
            CHECK(both && both->peaks.size() == 2);
            CHECK(both && close(both->evidence.nc, expected));
        }
        const auto first = measure(-1., half);
        const auto rest = measure(half, half + 1.);
        CHECK(first && rest && close(first->evidence.nc + rest->evidence.nc, expected));
        const auto excluded = measure(-1., half - 1.);
        CHECK(excluded && excluded->peaks.size() == 1 &&
              close(excluded->evidence.nc, central->evidence.nc));
    }
}

/// @brief Check the steep change in overlap curvature near a high-speed conjunction.
/// @details Reflection of time and the tangential axis must preserve the standardized
/// squared miss, including when a relaxed linearized update would oscillate.
void large_dispersion() {
    auto e = circular();
    e.primary.velocity_mps[1] = 7500.;
    e.secondary.velocity_mps[1] = -7500.;
    e.secondary.position_m[0] += 137.;
    e.radius_m = 60.;
    constexpr std::array variances{450., 10., 480.5, 1., 1., 1.};
    for (int i = 0; i < 6; ++i)
        e.primary_covariance[i][i] = e.secondary_covariance[i][i] = variances[i];
    double previous = 0.;
    for (double t : {.0038, .004, .008, .0093, .025}) {
        const auto past = overlap(e, -t), future = overlap(e, t);
        CHECK(past && future);
        if (!past || !future) continue;
        CHECK(close(past->mahalanobis2, future->mahalanobis2, 1e-7));
        CHECK(future->mahalanobis2 > previous);
        previous = future->mahalanobis2;
    }
}

/// @brief Distinguish the marginal, summed position and inverse-sum floors at a coincident mean.
void conditioning() {
    auto e = circular();
    e.primary_covariance[2][2] = e.secondary_covariance[2][2] = 0.;
    const double floor = std::pow(1.e-4 * e.radius_m, 2);
    const auto singular = overlap(e, 0.);
    CHECK(singular && singular->remediation.clipped >= 3 &&
          singular->remediation.floor_m2 == floor && singular->mahalanobis2 == 0.);
    const auto strict = overlap(e, 0., 64, rates::Conditioning::strict);
    CHECK(!strict && strict.error() == Error::covariance);
    const auto projected = two_dimensional(e, {.use_plane = true});
    // In the cross-track zero-width limit the disk is a strip of half-width 5 m.
    const double strip = std::erf(e.radius_m / (10. * std::numbers::sqrt2));
    CHECK(projected && projected->remediation.clipped > 0 &&
          close(projected->evidence.nc, strip, 1.e-8));
    CHECK(projected && projected->plane_covariance && projected->plane_covariance->remediated &&
          projected->plane_covariance->adjusted_variances_m2[1] == floor);
    CHECK(!two_dimensional(e, {.use_plane = true, .conditioning = rates::Conditioning::strict}));
    const auto narrow = three_dimensional(e);
    CHECK(narrow && narrow->remediation.clipped > 0 && close(narrow->evidence.nc, strip));
    CHECK(!three_dimensional(e, {.conditioning = rates::Conditioning::strict}));

    // The marginal floor alone should leave a well-resolved combined distribution unchanged.
    e = circular();
    for (unsigned i = 0; i < 3; ++i) {
        e.primary_covariance[i][i] = 1.e-16;
        e.secondary_covariance[i][i] = 100.;
    }
    const double rayleigh = -std::expm1(-.125);
    const auto assessment = assess(e);
    CHECK(assessment && assessment->remediation.clipped > 0);
    const auto reduced = two_dimensional(e);
    CHECK(reduced && reduced->remediation.clipped > 0 &&
          close(reduced->evidence.nc, rayleigh, 2.e-9));
    const auto integrated = three_dimensional(e);
    CHECK(integrated && integrated->remediation.clipped > 0 &&
          close(integrated->evidence.nc, rayleigh));
    const auto unmodified = overlap(e, 0., 64, rates::Conditioning::strict);
    CHECK(unmodified && unmodified->remediation.clipped == 0);

    // For H = 10 km the inverse-sum threshold is 10^-6 km^-2 = 10^-12 m^-2.
    e = circular();
    e.radius_m = 1.e4;
    e.primary_covariance[2][2] = e.secondary_covariance[2][2] = 1.e13;
    const auto broad = overlap(e, 0.);
    CHECK(broad && broad->remediation.precision_clipped == 1 &&
          broad->remediation.precision_floor_per_m2 == 1.e-12 && broad->remediation.clipped == 0);
    // Extending this extreme dispersion to all axes moves the common point toward Earth's
    // center. The local overlap iteration must report its failure to converge.
    for (unsigned i = 0; i < 2; ++i)
        e.primary_covariance[i][i] = e.secondary_covariance[i][i] = 1.e13;
    const auto unresolved = overlap(e, 0.);
    CHECK(!unresolved && unresolved.error() == Error::overlap);
}

/// @brief Reject ill-defined geometry, unphysical covariance and unfulfilled work limits.
void invalid() {
    auto e = circular();
    const auto budget = three_dimensional(e, {.max_samples = 1});
    CHECK(!budget && budget.error() == Error::work_limit);
    IntegrationWork cost;
    CHECK(three_dimensional_observed(e, {.max_samples = 1}, cost) ==
          std::unexpected(Error::work_limit));
    CHECK(cost.window && cost.work.samples == 1 && !cost.work.time_delta);
    CHECK(three_dimensional_observed(e, {.surface = {.max_order = 8}}, cost) ==
          std::unexpected(Error::angular));
    CHECK(cost.work.samples == 1 && cost.work.nodes > 0 && cost.work.angular_delta);
    CHECK(three_dimensional_observed(e, {.max_samples = 0}, cost) ==
          std::unexpected(Error::invalid_input));
    CHECK(!cost.domain && !cost.window && !cost.work.samples && !cost.work.nodes);
    CHECK(!two_dimensional(e, {.window = rates::Window{-1, 1}}));
    CHECK(!three_dimensional(e, {.window = rates::Window{-1, 1}, .full_window = true}));
    CHECK(!three_dimensional(e, {.window = rates::Window{1, 1}}));
    CHECK(!three_dimensional(e, {.surface = {.max_order = 7}}));
    CHECK(!three_dimensional(e, {.relative_tolerance = -1.}));
    CHECK(!three_dimensional(e, {.max_iterations = 0}));
    CHECK(!overlap(e, std::numeric_limits<double>::infinity()));
    const auto angular = two_dimensional(e, {.surface = {.max_order = 8}});
    CHECK(!angular && angular.error() == Error::angular);
    e.secondary.position_m[0] += 200.;
    const auto short_iteration = overlap(e, 0., 1);
    CHECK(!short_iteration && short_iteration.error() == Error::overlap);
    e.secondary.velocity_mps[1] *= 2.;
    const auto escape = assess(e);
    CHECK(!escape && escape.error() == Error::orbit);
    e = circular();
    e.radius_m = 0.;
    CHECK(!three_dimensional(e));
    e = circular();
    e.mu_m3_s2 = -1.;
    CHECK(!two_dimensional(e));
    e = circular();
    e.primary_covariance[1][2] = 1.;
    CHECK(!assess(e));
    e = circular();
    e.primary_covariance[4][4] = -1.;
    CHECK(!overlap(e, 0.));
    e = circular();
    e.secondary = e.primary;
    const auto stationary = two_dimensional(e);
    CHECK(!stationary && stationary.error() == Error::curvature);
}
} // namespace

/// @brief Run the orbital count and validation checks.
/// @return Nonzero if any expectation failed.
int main() {
    fast_limit();
    finite_limits();
    circular_variations();
    dependence();
    joint_center();
    repeated();
    window_endpoints();
    large_dispersion();
    conditioning();
    invalid();
    return finish();
}
