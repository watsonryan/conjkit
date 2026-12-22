/**
 * @file ephemeris_orbital.cpp
 * @brief Bound the orbital search interval and integrate the five-knot covariance model.
 * @author Watson
 */
#include "ephemeris_interval.hpp"
#include <conjkit/errors.hpp>
#include "ephemeris_orbit.hpp"
#include "ephemeris_orbit_bounds.hpp"
#include "ephemeris_search.hpp"

#include <algorithm>
#include <cmath>

namespace conjkit::ephemeris_pc::detail {
namespace {
/// @brief Select a broad geometric closest time from the relative chord.
/// @param a Primary source interval.
/// @param b Secondary source interval.
/// @param duration Merged duration in seconds.
/// @param radius Combined hard-body radius in meters.
/// @param cutoff Approximate distance threshold in standard deviations.
/// @param[out] guard Endpoint uncertainty margin for the complete stencil check.
/// @return A seed time or absence for a remote interval.
std::optional<double> seed(const Step& a, const Step& b, double duration, double radius,
                           double cutoff, orbit::Exclusion& guard) noexcept {
    using namespace hall::detail;
    const auto x = relative({a, a}, {b, b}, 0.), y = relative({a, a}, {b, b}, 1.);
    const Vec3 r = x.mean.position_m, delta = difference(y.mean.position_m, r);
    const double length2 = dot(delta, delta);
    const double f = length2 == 0. ? .5 : std::clamp(-dot(r, delta) / length2, 0., 1.);
    const double distance = norm(difference(r, scale(delta, -f)));
    // Bound the cubic's deviation from its chord by the larger of its
    // two interior Bezier control offsets. Pad for higher-order interpolation.
    const auto bend = [&](Vec3 velocity) {
        return norm(difference(scale(velocity, duration), delta)) / 3.;
    };
    const double error = std::max(bend(x.mean.velocity_mps), bend(y.mean.velocity_mps));
    const auto sigma = [](const rates::Flow& q) {
        const auto& c = q.position_m2;
        return std::sqrt(c[0][0] + c[1][1] + c[2][2]);
    };
    guard = {{}, radius + 2. * cutoff * std::max(sigma(x), sigma(y))};
    if (distance > guard.threshold + 2. * error) return {};
    return f * duration;
}

/// @brief Center and clip a local orbital window with the linearized position metric.
/// @param pair Interpolated pair and model controls.
/// @param center Geometric seed time.
/// @param[out] guard Local projected support for checking each proposed exclusion.
/// @param duration Full merged duration in seconds.
/// @param[in,out] cell Interpolation and covariance diagnostics.
/// @return Numerical support in seconds. Empty support denotes a screened interval.
std::expected<rates::Window, rates::Error> support(const orbit::Pair& pair, double center,
                                                   double duration, orbit::Exclusion& guard,
                                                   Segment& cell) noexcept {
    using namespace hall::detail;
    const auto state = orbit::search_flow(pair, center, cell);
    if (!state) return error_of(state);
    const auto& c = state->position_m2;
    const auto& r = state->mean.position_m;
    const auto& v = state->mean.velocity_mps;
    // Rows of the adjugate give inverse-weighted velocity and miss.
    const Covariance3 adj{{cross(c[1], c[2]), cross(c[2], c[0]), cross(c[0], c[1])}};
    const double determinant = dot(c[0], adj[0]);
    const auto g = map(adj, v);
    const double speed = dot(v, g);
    if (!(determinant > 0. && speed > 0.)) return rates::Window{0., duration};
    const double dt = -dot(g, r) / speed;
    const auto m = difference(r, scale(v, -dt)), normal = map(adj, m);
    const auto z = pair.options.tail_sigma;
    const double q = dot(m, normal);
    const double along = z * std::sqrt(determinant * speed) + pair.radius * norm(g);
    if (q > 0) {
        guard = {normal, z * std::sqrt(determinant * q) + pair.radius * norm(normal), g, along};
        if (q > guard.threshold) return rates::Window{};
    }
    guard = {g, along};
    const double half = (z * std::sqrt(determinant / speed) + pair.radius * norm(g) / speed) * 1.1;
    if (!std::isfinite(half) || !std::isfinite(dt))
        return std::unexpected(rates::Error::numerical_range);
    return rates::Window{std::max(0., center + dt - half), std::min(duration, center + dt + half)};
}

/// @brief Integrate interpolation sensitivity on the adopted time mesh.
/// @param pair Local orbital anchors.
/// @param history Blended Simpson history.
/// @param options Integration budget and angular controls.
/// @param[in,out] audit Covariance and directional limit diagnostics at all four corners.
/// @return Endpoint rate range integrals and mesh-sensitive root-sum-square deviation.
std::expected<Interpolation, rates::Error> spread(const orbit::Pair& pair,
                                                  const rates::History& history,
                                                  const rates::Options& options,
                                                  rates::Remediation& audit) {
    const auto& rows = history.samples;
    const auto step = (rows.back().time_s - rows.front().time_s) / (rows.size() - 1);
    Interpolation result{};
    double weighted_variation = 0., weighted_rate = 0.;
    std::size_t remaining = options.max_nodes - history.nodes;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const double t = rows[i].time_s, nominal = rows[i].rate.per_s;
        const auto a = orbit::estimates(pair.first, pair.second, t, pair.options.mu_m3_s2);
        const auto b = orbit::estimates(pair.third, pair.fourth, t, pair.options.mu_m3_s2);
        if (!a || !b) return std::unexpected(!a ? a.error() : b.error());
        double low = nominal, high = nominal, mean = 0., squared = 0.;
        for (unsigned k = 0; k < 4; ++k) {
            auto state =
                orbit::relative((*a)[k / 2], (*b)[k % 2], pair.radius, pair.options, audit);
            if (!state) return error_of(state);
            const auto rate =
                rates::instantaneous_orbital(*state, HardBodyRadius{pair.radius}, options.surface,
                                             pair.options.conditioning, audit);
            if (!rate) return error_of(rate);
            if (rate->nodes > remaining) return std::unexpected(rates::Error::work_limit);
            remaining -= rate->nodes;
            const double q = rate->per_s;
            low = std::min(low, q);
            high = std::max(high, q);
            const auto delta = q - mean;
            mean += delta / (k + 1);
            squared += delta * (q - mean);
        }
        const double weight = step / 3. * (i == 0 || i + 1 == rows.size() ? 1. : i % 2 ? 4. : 2.);
        weighted_variation += weight * nominal * std::sqrt(std::max(0., squared / 3.));
        weighted_rate += weight * nominal * nominal;
        result.minimum_nc += weight * low;
        result.maximum_nc += weight * high;
        result.uncertainty =
            std::hypot(result.uncertainty, weight * std::sqrt(std::max(0., squared / 3.)));
    }
    if (weighted_rate > 0.)
        result.uncertainty = std::max(result.uncertainty,
                                      history.evidence.nc * (weighted_variation / weighted_rate));
    result.minimum_nc = std::min(result.minimum_nc, history.evidence.nc);
    result.maximum_nc = std::max(result.maximum_nc, history.evidence.nc);
    return result;
}
} // namespace

std::expected<rates::History, rates::Error> orbital_history(Track a, std::size_t i, Track b,
                                                            std::size_t j, double radius,
                                                            const Options& options, Segment& s) {
    const auto& model = *options.orbital;
    const auto duration = orbit::offset(s.end, s.begin);
    const auto screened = [&] {
        s.screened = true;
        rates::History h{};
        h.evidence = *rates::interpret(0., options.integration.probability);
        h.samples = {{0., {}}, {duration * .5, {}}, {duration, {}}};
        if (model.diagnostics) s.interpolation.emplace();
        return h;
    };
    // A coarse distance estimate cannot validate missing or unusable interpolation support.
    auto l1 = orbit::anchor(a, i - 1, s.begin, options), r1 = orbit::anchor(a, i, s.begin, options);
    auto l2 = orbit::anchor(b, j - 1, s.begin, options), r2 = orbit::anchor(b, j, s.begin, options);
    for (const auto* q : {&l1, &r1, &l2, &r2})
        if (!*q) return error_of(*q);
    const orbit::Pair pair{*l1, *r1, *l2, *r2, radius, model};
    rates::Window window{0., duration};
    if (model.tail_sigma > 0.) {
        orbit::Exclusion guard{};
        const auto center =
            seed(step(a, i, s), step(b, j, s), duration, radius, model.tail_sigma, guard);
        rates::Window proposed{};
        if (center) {
            const auto range = support(pair, *center, duration, guard, s);
            if (!range) return error_of(range);
            proposed = *range;
        }
        // The cubic seed and local tangent can each miss an interior visit.
        // Check both omitted tails against the actual five-knot model.
        if (proposed.begin_s >= proposed.end_s) {
            if (orbit::can_omit(pair, guard, 0., duration)) return screened();
        } else if (orbit::can_omit(pair, guard, 0., proposed.begin_s) &&
                   orbit::can_omit(pair, guard, proposed.end_s, duration)) {
            window = proposed;
        }
    }
    const auto path = [&](double t) -> std::expected<rates::Flow, rates::Error> {
        auto g = pair.at(t, s.remediation);
        if (!g) return error_of(g);
        return rates::condition_orbital(*g, HardBodyRadius{radius}, model.conditioning,
                                        s.remediation);
    };
    auto history = rates::integrate(path, window, HardBodyRadius{radius}, options.integration);
    if (history) {
        s.remediation.nonpositive_directions += history->quality.nonpositive_directions;
        s.remediation.negative_directions += history->quality.negative_directions;
    }
    if (history && model.diagnostics) {
        const auto diagnostic = spread(pair, *history, options.integration, s.remediation);
        if (!diagnostic) return error_of(diagnostic);
        s.interpolation = *diagnostic;
    }
    return history;
}
} // namespace conjkit::ephemeris_pc::detail
