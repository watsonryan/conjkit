/**
 * @file hall_integration.cpp
 * @brief Encounter window search and adaptive time integration of the Hall inward flux.
 * @author Watson
 */
#include "hall_overlap.hpp"
#include "hall_surface.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

namespace conjkit::hall {
namespace {
using namespace detail;
/// @brief Radial derivative of half the squared nominal separation.
/// @param p Prepared orbit pair.
/// @param t Time from the common epoch in seconds.
/// @return Relative position dotted into velocity or a propagation error.
std::expected<double, Error> slope(const Pair& p, double t) noexcept {
    const auto a = cartesian(p.orbits[0].epoch, t, p.mu), b = cartesian(p.orbits[1].epoch, t, p.mu);
    if (!a || !b) return std::unexpected(Error::orbit);
    double value{};
    for (int i = 0; i < 3; ++i)
        value = std::fma(a->state[i] - b->state[i], a->state[i + 3] - b->state[i + 3], value);
    return value;
}

/// @brief Locate the neighboring separation maxima which bound a conjunction.
/// @param p Prepared orbit pair.
/// @return Encounter segment or a propagation error.
std::expected<rates::Window, Error> limits(const Pair& p) noexcept {
    rates::Window bounds{-.5 * p.period, .5 * p.period};
    for (int direction : {-1, 1}) {
        const double dt = direction * p.period / 128.;
        const auto start = slope(p, 0.);
        if (!start) return std::unexpected(start.error());
        double previous = direction * (*start);
        for (int i = 1; i <= 144; ++i) {
            const auto next = slope(p, i * dt);
            if (!next) return std::unexpected(next.error());
            if (previous > 0 && direction * (*next) <= 0 &&
                i * dt * direction > direction * p.linear_time) {
                double left = (i - 1) * dt, right = i * dt;
                for (int k = 0; k < 40; ++k) {
                    const double mid = std::midpoint(left, right);
                    const auto value = slope(p, mid);
                    if (!value) return std::unexpected(value.error());
                    if (direction * (*value) > 0)
                        left = mid;
                    else
                        right = mid;
                }
                if (direction < 0)
                    bounds.begin_s = std::midpoint(left, right);
                else
                    bounds.end_s = std::midpoint(left, right);
                break;
            }
            previous = direction * (*next);
        }
    }
    return bounds;
}

/// @brief Mesh starting points centered on all candidate overlap peaks.
struct Grid {
    rates::Window bounds{};      ///< Actual integration limits.
    std::vector<double> knots{}; ///< Seed epochs in ascending order.
};

/// @brief Survey the segment before assigning the adaptive quadrature intervals.
/// @param p Prepared orbit pair.
/// @param domain Time span to inspect in seconds.
/// @param o Numerical controls and integration policy.
/// @return Temporal mesh with local refinements near candidate peaks.
std::expected<Grid, Error> survey(const Pair& p, rates::Window domain, const Options& o) {
    const auto [a, b] = domain;
    const double duration = b - a;
    const auto count = std::ceil(128 * duration / p.period);
    if (count > 4096) return std::unexpected(Error::work_limit);
    const int n = std::max(16, static_cast<int>(count));
    std::vector<double> q(n + 1);
    const double dt = duration / n;
    const auto epoch = [&](int i) { return i == n ? b : a + i * dt; };
    for (int i = 0; i <= n; ++i) {
        const auto value = local(p, epoch(i), o.max_iterations, true);
        if (!value) return std::unexpected(value.error());
        q[i] = value->q;
    }
    std::vector<double> knots;
    // Place knots at multiples of the local peak width. A fast crossing
    // can occupy less than one millionth of the segment.
    const auto add = [&](double center, double width) {
        for (double k : {-12., -8., -4., -2., 0., 2., 4., 8., 12.}) {
            const auto t = center + k * width;
            if (t >= a && t <= b) knots.push_back(t);
        }
    };
    const auto main = peak(p, o.max_iterations);
    if (main) {
        const auto speed = norm(main->center.value.state.mean.velocity_mps);
        add(main->center.time, main->sigma + (speed > 0 ? p.radius / speed : 0.));
    }
    // A narrow passage inside the first or last survey cell can be closest to
    // an endpoint. Seed one-sided minima too. Only in-window knots contribute.
    for (int i = 0; i <= n; ++i)
        if ((!i || q[i] <= q[i - 1]) && (i == n || q[i] < q[i + 1])) {
            Pair seed = p;
            seed.linear_time = epoch(i);
            seed.linear_width = dt * .5;
            const auto nominal = peak(seed, o.max_iterations, true);
            if (!nominal) continue;
            if (main && std::abs(nominal->center.time - main->center.time) < 2 * main->sigma)
                continue;
            if (nominal->center.value.mahalanobis2 > 4096) continue;
            seed.linear_time = nominal->center.time;
            seed.linear_width = nominal->sigma;
            const auto refined = peak(seed, o.max_iterations);
            if (refined) {
                if (!main || std::abs(refined->center.time - main->center.time) > main->sigma)
                    add(refined->center.time, refined->sigma);
            } else
                add(seed.linear_time, seed.linear_width);
        }
    if (knots.empty() || o.full_window || o.window || p.speed == 0.) {
        knots.push_back(a);
        knots.push_back(b);
    }
    if (knots.size() < 2) {
        knots.push_back(a);
        knots.push_back(b);
    }
    std::sort(knots.begin(), knots.end());
    const double left = knots.front(), right = knots.back();
    for (int i = 1; i < n; ++i) {
        const double t = a + i * dt;
        if (t > left && t < right) knots.push_back(t);
    }
    std::sort(knots.begin(), knots.end());
    knots.erase(std::unique(knots.begin(), knots.end()), knots.end());
    return Grid{{left, right}, std::move(knots)};
}

/// @brief Bound orbital position variation over a forty-sigma standardized error ball.
/// @param orbit Epoch element chart and uncertainty factor.
/// @param mu Gravitational parameter in SI units.
/// @param t Signed elapsed seconds.
/// @return Conservative distance bound in meters or infinity when the ball leaves the chart.
double variation(const Orbit& orbit, double mu, double t) noexcept {
    const auto& z = orbit.epoch.values;
    Vector6 d{};
    for (int i = 0; i < 6; ++i)
        d[i] = 40 * std::sqrt(inner(orbit.uncertainty[i], orbit.uncertainty[i]));
    const double de = std::hypot(d[1], d[2]);
    const double e = std::hypot(z[1], z[2]) + de;
    if (!(e < 1) || !(z[0] > d[0])) return std::numeric_limits<double>::infinity();
    const double axis = std::cbrt(mu / z[0] / z[0]);
    const double largest = std::cbrt(mu / (z[0] - d[0]) / (z[0] - d[0]));
    // Kepler's derivative in eccentric longitude is at least 1-e.
    // The orbital plane frame rotates by at most twice the change in
    // stereographic tilt. The eccentricity shape map has norm at most one.
    const double angle = (d[5] + std::abs(t) * d[0] + de) / (1. - e);
    const double plane = 2 * std::hypot(d[3], d[4]);
    const double shape = (2 * e + e * e * e / std::sqrt(1 - e * e)) * de;
    return (largest - axis) * (1 + e) + axis * (angle + de + shape + plane * (1 + e));
}

/// @brief Shared cache of rates used by nested time refinements.
struct Integrator {
    const Pair& p;                         ///< Prepared orbits and joint covariance.
    const Options& o;                      ///< Work budget and convergence thresholds.
    Result& result;                        ///< Cumulative quadrature diagnostics.
    rates::Work& work;                     ///< Charged samples, nodes and convergence diagnostics.
    std::map<double, rates::Rate> cache{}; ///< One flux evaluation per offset.

    /// @brief Evaluate the flux at one epoch, caching even remote tail samples.
    /// @param t Epoch offset in seconds.
    /// @return Entries per second or a sampling error.
    std::expected<double, Error> evaluate(double t) {
        const auto found = cache.find(t);
        if (found != cache.end()) return found->second.per_s;
        if (work.samples >= o.max_samples) return std::unexpected(Error::work_limit);
        ++work.samples;
        const auto nominal = local(p, t, o.max_iterations, true);
        if (!nominal) return std::unexpected(nominal.error());
        const auto remote = [&](const Local& state, double limit) {
            const auto& g = state.value.state;
            const double d = norm(map(state.weight.precision, g.mean.position_m));
            return state.value.mahalanobis2 - 2 * p.radius * d > limit;
        };
        // Outside numerical support, an attempt to put both objects at
        // their most probable common point can require unbound orbits.
        if (norm(nominal->value.state.mean.position_m) >
            p.radius + variation(p.orbits[0], p.mu, t) + variation(p.orbits[1], p.mu, t)) {
            work.underflow = cache[t].underflow = true;
            return 0.;
        }
        const auto sample = local(p, t, o.max_iterations);
        if (!sample) return std::unexpected(sample.error());
        result.overlap_iterations = std::max(result.overlap_iterations, sample->value.iterations);
        if (remote(*sample, 1390.)) {
            work.underflow = cache[t].underflow = true;
            return 0.;
        }
        const auto rate = rates::detail::measure(sample->value.state, p.radius, o.surface, work,
                                                 o.conditioning, p.diagnostics);
        if (!rate) return std::unexpected(translate(rate.error()));
        result.nodes += rate->nodes;
        cache.emplace(t, *rate);
        return rate->per_s;
    }
};

/// @brief Nested Simpson estimates of entry mass and time moments on one interval.
struct Panel {
    double a{};      ///< Earlier epoch.
    double b{};      ///< Later epoch.
    double mass{};   ///< Refined integrated count.
    double delta{};  ///< Absolute coarse to fine change divided by fifteen.
    double area{};   ///< Integrated flux weighted by effective fraction of solid angle.
    double mean{};   ///< Rate-weighted time relative to the integration origin.
    double second{}; ///< Weighted square of the time offset.
};
/// @brief Evaluate one interval with two and four trapezoid widths per Simpson estimate.
/// @param run Shared rate cache and controls.
/// @param a Left endpoint in seconds.
/// @param b Right endpoint in seconds.
/// @param origin Reference time for centered moments.
/// @return Integral estimates or a failed time sample.
std::expected<Panel, Error> integrate_panel(Integrator& run, double a, double b, double origin) {
    const double c = std::midpoint(a, b);
    const std::array offsets{a, std::midpoint(a, c), c, std::midpoint(c, b), b};
    constexpr std::array weights{1., 4., 2., 4., 1.};
    Panel panel{a, b};
    double coarse{};
    for (int i = 0; i < 5; ++i) {
        const double t = offsets[i];
        if (i && t <= offsets[i - 1]) return std::unexpected(Error::numerical_range);
        const auto rate = run.evaluate(t);
        if (!rate) return std::unexpected(rate.error());
        const double mass = *rate * ((b - a) / 12.);
        if (i % 2 == 0) coarse += (i == 2 ? 8. : 2.) * mass;
        const double w = mass * weights[i];
        panel.mass += w;
        panel.area += w * run.cache.at(t).effective_fraction;
        panel.mean += w * (t - origin);
        panel.second += w * (t - origin) * (t - origin);
    }
    panel.delta = std::abs(panel.mass - coarse) / 15.;
    return panel;
}

/// @brief Integrate the time history and refine intervals contributing the largest error.
/// @param run Shared integration cache and controls.
/// @param grid Starting mesh and integration limits.
/// @return Success with results stored in run or a typed failure.
std::expected<void, Error> integrate(Integrator& run, const Grid& grid) {
    const auto& o = run.o;
    auto& r = run.result;
    const auto origin = std::midpoint(grid.bounds.begin_s, grid.bounds.end_s);
    std::vector<Panel> panels;
    for (std::size_t i = 1; i < grid.knots.size(); ++i) {
        const auto p = integrate_panel(run, grid.knots[i - 1], grid.knots[i], origin);
        if (!p) return std::unexpected(p.error());
        panels.push_back(*p);
    }
    for (unsigned level = 0; level <= o.max_refinements; ++level) {
        double count{}, delta{}, first{}, second{}, area{};
        for (const auto& p : panels) {
            count += p.mass;
            delta += p.delta;
            first += p.mean;
            second += p.second;
            area += p.area;
        }
        if (!std::isfinite(count) || !std::isfinite(second))
            return std::unexpected(Error::numerical_range);
        if (!std::isfinite(delta)) return std::unexpected(Error::numerical_range);
        run.work.refinements = level;
        run.work.time_delta = delta;
        if (level && count == 0 && !r.nodes) return std::unexpected(Error::numerical_range);
        const double tol = o.absolute_tolerance + count * o.relative_tolerance;
        if (level && delta <= tol && count > 0) {
            r.evidence = *rates::interpret(count, o.probability);
            r.effective_fraction = area / count;
            r.inaccurate = std::max(0., 1. - r.effective_fraction / .01);
            r.refinements = level;
            r.refinement_delta = delta;
            const double mean = first / count;
            r.mean_time_s = origin + mean;
            r.sigma_time_s = std::sqrt(std::max(0., std::fma(-mean, mean, second / count)));
            return {};
        }
        if (level == o.max_refinements) return std::unexpected(Error::time);
        std::vector<Panel> next;
        for (const auto& p : panels) {
            if (count > 0 && p.delta <= .5 * tol * (1. / panels.size() + p.mass / count) &&
                (level || p.mass == 0)) {
                next.push_back(p);
                continue;
            }
            const double c = std::midpoint(p.a, p.b);
            const auto left = integrate_panel(run, p.a, c, origin);
            if (!left) return std::unexpected(left.error());
            const auto right = integrate_panel(run, c, p.b, origin);
            if (!right) return std::unexpected(right.error());
            next.push_back(*left);
            next.push_back(*right);
        }
        panels.swap(next);
    }
    return std::unexpected(Error::time);
}
} // namespace

/// @brief Search the dynamical segment and integrate the time-dependent inward crossing rate.
std::expected<Result, Error> three_dimensional(const Encounter& encounter, Options o) {
    IntegrationWork work;
    return three_dimensional_observed(encounter, o, work);
}

std::expected<Result, Error> three_dimensional_observed(const Encounter& encounter, Options o,
                                                        IntegrationWork& work) {
    work = {};
    if (!valid(o, true)) return std::unexpected(Error::invalid_input);
    const auto p = initialize(encounter, o.conditioning, work.remediation);
    if (!p) return std::unexpected(p.error());
    const auto segment = limits(*p);
    if (!segment) return std::unexpected(segment.error());
    work.domain = o.window.value_or(*segment);
    const auto grid = survey(*p, *work.domain, o);
    if (!grid) return std::unexpected(grid.error());
    Result r{};
    r.method = o.full_window ? Method::extended : Method::integrated;
    r.window = grid->bounds;
    r.segment = *segment;
    work.window = grid->bounds;
    Integrator run{*p, o, r, work.work};
    const auto success = integrate(run, *grid);
    if (!success) return std::unexpected(success.error());
    const auto it =
        std::max_element(run.cache.begin(), run.cache.end(), [](const auto& a, const auto& b) {
            return a.second.per_s < b.second.per_s;
        });
    r.peak_time_s = it->first;
    const double cutoff = it->second.per_s * 2.54088e-6;
    double left = r.peak_time_s, right = left;
    for (const auto& [time, rate] : run.cache) {
        r.samples.push_back({time, rate});
        if (rate.per_s >= cutoff) {
            left = std::min(left, time);
            right = std::max(right, time);
        }
    }
    for (std::size_t i = 0; i < r.samples.size(); ++i) {
        const auto& sample = r.samples[i];
        const auto& previous = i ? r.samples[i - 1] : sample;
        const auto& next = i + 1 < r.samples.size() ? r.samples[i + 1] : sample;
        if (sample.rate.per_s > 0 && (!i || sample.rate.per_s > previous.rate.per_s) &&
            sample.rate.per_s >= next.rate.per_s) {
            r.peaks.push_back({sample.time_s, sample.rate.per_s, previous.time_s, next.time_s,
                               !i || i + 1 == r.samples.size()});
        }
    }
    r.extended = (right - left) / (segment->end_s - segment->begin_s);
    r.offset = std::max(left / segment->begin_s, right / segment->end_s);
    r.remediation = work.remediation;
    return r;
}
} // namespace conjkit::hall
