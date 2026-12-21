/**
 * @file hall.cpp
 * @brief Density peak search, encounter-plane applicability and time-reduced Hall estimates.
 * @author Watson
 */
#include "hall_overlap.hpp"
#include "hall_surface.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>

namespace conjkit::hall {
namespace detail {
Error translate(rates::Error error) noexcept {
    switch (error) {
    case rates::Error::invalid_input:
        return Error::invalid_input;
    case rates::Error::covariance:
        return Error::covariance;
    case rates::Error::nonpositive_curvature:
        return Error::curvature;
    case rates::Error::surface_convergence:
        return Error::angular;
    case rates::Error::time_convergence:
        return Error::time;
    case rates::Error::work_limit:
        return Error::work_limit;
    case rates::Error::numerical_range:
        return Error::numerical_range;
    }
    return Error::numerical_range;
}

bool valid(const Options& o, bool integral) noexcept {
    return o.max_iterations >= 1 && o.max_iterations <= 1024 &&
           rates::interpret(0, o.probability).has_value() &&
           (integral ? !o.use_plane : (!o.window && !o.full_window)) && o.surface.max_order >= 8 &&
           o.surface.max_order <= 128 && std::has_single_bit(o.surface.max_order) &&
           o.surface.relative_tolerance > 0 && o.surface.relative_tolerance < 1 &&
           o.surface.absolute_tolerance >= 0 && std::isfinite(o.surface.absolute_tolerance) &&
           o.relative_tolerance > 0 && o.relative_tolerance < 1 && o.absolute_tolerance >= 0 &&
           std::isfinite(o.absolute_tolerance) && o.max_refinements > 0 &&
           o.max_refinements <= 24 && o.max_samples >= 1 && o.max_samples <= 1000000 &&
           (!o.window || (!o.full_window && o.window->begin_s < o.window->end_s &&
                          std::isfinite(o.window->end_s - o.window->begin_s)));
}

std::expected<Peak, Error> peak(const Pair& p, unsigned limit, bool nominal) noexcept {
    if (!(p.speed > 0)) return std::unexpected(Error::curvature);
    double t = p.linear_time;
    double h = std::min(p.linear_width, p.period / 16.);
    unsigned iterations{};
    for (unsigned pass = 0; pass < 24; ++pass) {
        const auto left = local(p, t - h, limit, nominal), center = local(p, t, limit, nominal),
                   right = local(p, t + h, limit, nominal);
        if (!left || !center || !right)
            return std::unexpected(!left ? left.error() : !center ? center.error() : right.error());
        iterations = std::max({iterations, left->value.iterations, center->value.iterations,
                               right->value.iterations});
        const double second = (left->q - center->q) + (right->q - center->q);
        if (!(second > 0)) {
            t += left->q < right->q ? -h : h;
            continue;
        }
        const double dt = .5 * h * (left->q - right->q) / second;
        const double sigma = h * std::sqrt(2. / second);
        if (pass > 0 && std::abs(dt) < 1e-6 * sigma && std::abs(h / sigma - 1) < 1e-5)
            return Peak{*center,
                        {left->value.state, center->value.state, right->value.state},
                        h,
                        sigma,
                        iterations};
        t += std::clamp(dt, -8 * h, 8 * h);
        h = std::clamp(sigma, .1 * h, 10 * h);
    }
    return std::unexpected(Error::curvature);
}
} // namespace detail

namespace {
using namespace detail;
/// @brief Normal quantile for a two-sided excluded mass of 1e-16.
constexpr double tails = 8.304785425194114;

/// @brief Separate the density maximum from the finite-width parabolic expansion.
/// @param p Prepared orbit pair.
/// @param k Approximate time, duration and covariance at peak density.
/// @param limit Maximum overlap iterations at any epoch.
/// @return Refined local density peak and symmetric Gaussian expansion points.
std::expected<Peak, Error> refine_peak(const Pair& p, Peak k, unsigned limit) noexcept {
    double t = k.center.time;
    const double step = .02 * k.sigma;
    for (int i = 0; i < 10; ++i) {
        const auto a = local(p, t - step, limit), b = local(p, t, limit),
                   c = local(p, t + step, limit);
        if (!a || !b || !c) return std::unexpected(!a ? a.error() : !b ? b.error() : c.error());
        const double curvature = (a->q - b->q) + (c->q - b->q);
        if (!(curvature > 0)) return std::unexpected(Error::curvature);
        const double change = .5 * step * (a->q - c->q) / curvature;
        k.iterations =
            std::max({k.iterations, a->value.iterations, b->value.iterations, c->value.iterations});
        k.center = *b;
        if (std::abs(change) < 1e-5 * k.sigma) break;
        if (std::abs(change) > k.sigma || i == 9) return std::unexpected(Error::curvature);
        t += change;
    }
    double h = k.sigma;
    for (int i = 0; i < 16; ++i) {
        const auto a = local(p, t - h, limit), c = local(p, t + h, limit);
        if (!a || !c) return std::unexpected(!a ? a.error() : c.error());
        k.iterations = std::max({k.iterations, a->value.iterations, c->value.iterations});
        const double curvature = (a->q - k.center.q) + (c->q - k.center.q);
        if (!(curvature > 0)) return std::unexpected(Error::curvature);
        const double next = h * std::sqrt(2. / curvature);
        if (std::abs(next - h) < 1e-6 * h)
            return Peak{k.center,
                        {a->value.state, k.center.value.state, c->value.state},
                        h,
                        next,
                        k.iterations};
        h = next;
    }
    return std::unexpected(Error::curvature);
}

/// @brief Project an effective Gaussian onto the plane orthogonal to conditional drift.
/// @param point Density peak and its precision matrix.
/// @param radius Combined hard-body radius in meters.
/// @param policy Projected PcCircle policy.
/// @param[out] audit Original and adjusted principal variances of the plane.
/// @return Disk estimate when the conditional velocity defines a supported plane.
std::optional<double> alternative(const Local& point, double radius, rates::Conditioning policy,
                                  std::optional<pc::CovarianceAudit>& audit) noexcept {
    const auto& g = point.value.state;
    const auto r = g.mean.position_m;
    const auto v = difference(g.mean.velocity_mps,
                              map(g.velocity_position_m2ps, map(point.weight.precision, r)));
    if (!(norm(v) > 0)) return {};
    const auto z = scale(v, 1. / norm(v));
    const auto tangent = cross(z, std::abs(z[0]) < .8 ? Vec3{1, 0, 0} : Vec3{0, 1, 0});
    const auto x = scale(tangent, 1. / norm(tangent)), y = cross(z, x);
    const auto a = map(g.position_m2, x), b = map(g.position_m2, y);
    const auto conditioned =
        pc::condition({{dot(x, r), dot(y, r)}, dot(x, a), dot(y, a), dot(y, b)}, radius,
                      pc::Conditioning::principal, policy);
    if (!conditioned) return {};
    audit = conditioned->audit;
    const auto mass = pc::disk(conditioned->plane, radius);
    if (!mass) return {};
    return mass->probability;
}

/// @brief Symmetric fractional discrepancy, defined at a pair of zero estimates.
/// @param a First nonnegative estimate.
/// @param b Second nonnegative estimate.
/// @return Difference divided by the mean.
double disagreement(double a, double b) noexcept {
    return a == b ? 0. : std::abs(a - b) / std::midpoint(a, b);
}
} // namespace

/// @brief Estimate the curvature correction and duration for a plane assessment.
std::expected<Assessment, Error> assess(const Encounter& encounter,
                                        rates::Conditioning conditioning) noexcept {
    rates::Remediation diagnostics{};
    const auto p = initialize(encounter, conditioning, diagnostics);
    if (!p) return std::unexpected(p.error());
    const auto k = peak(*p, 64);
    if (!k) return std::unexpected(k.error());
    const auto& g = k->center.value.state;
    const double speed = norm(g.mean.velocity_mps);
    const double correction = std::log(speed / p->speed) + std::log(k->sigma / p->linear_width) +
                              .5 * (p->linear_q - k->center.q);
    if (!std::isfinite(correction)) return std::unexpected(Error::numerical_range);
    const double t = k->center.time, h = tails * k->sigma;
    const double term = 2 * p->radius * norm(map(k->center.weight.precision, g.mean.position_m));
    double bound{};
    for (auto row : g.position_m2)
        bound = std::max(bound, std::abs(row[0]) + std::abs(row[1]) + std::abs(row[2]));
    const double q =
        std::max(0., k->center.value.mahalanobis2 - term + p->radius * p->radius / bound) +
        k->center.weight.log_det;
    const double high =
        std::exp(std::min(0., 2 * std::log(p->radius) + std::log(speed * k->sigma * .5) - .5 * q));
    const double left = std::min(t - h, p->linear_time - tails * p->linear_width);
    const double right = std::max(t + h, p->linear_time + tails * p->linear_width);
    return Assessment{std::min(1., (right - left) / p->period),
                      std::min(1., std::max(-left, right) / p->period),
                      -std::expm1(-std::abs(correction)),
                      correction,
                      high,
                      t,
                      k->sigma,
                      {left, right},
                      diagnostics};
}

/// @brief Reduce the local density in time and retain the effective encounter-plane estimate.
std::expected<Result, Error> two_dimensional(const Encounter& encounter, Options o) {
    if (!valid(o, false)) return std::unexpected(Error::invalid_input);
    Result r{};
    const auto p = initialize(encounter, o.conditioning, r.remediation);
    if (!p) return std::unexpected(p.error());
    const auto rough = peak(*p, o.max_iterations);
    if (!rough) return std::unexpected(rough.error());
    const auto k = refine_peak(*p, *rough, o.max_iterations);
    if (!k) return std::unexpected(k.error());
    r.plane_alternative = alternative(k->center, p->radius, o.conditioning, r.plane_covariance);
    const auto value = rates::detail::reduce(k->states, k->step, p->radius, o.surface,
                                             o.conditioning, r.remediation);
    if (!value && !o.use_plane) return std::unexpected(translate(value.error()));
    r.peak_time_s = k->center.time;
    r.overlap_iterations = k->iterations;
    r.mean_time_s = r.peak_time_s;
    r.sigma_time_s = k->sigma;
    r.inaccurate = 2.;
    if (value) {
        r.lebedev = value->lebedev;
        const auto& full = value->full;
        r.refined = full.evidence.nc;
        r.mean_time_s += full.mean_time_s;
        r.sigma_time_s = full.sigma_time_s;
        r.nodes = full.nodes;
        r.refinements = full.order;
        r.refinement_delta = full.refinement_delta;
        r.method = Method::reduced_full;
        r.evidence = *rates::interpret(*r.refined, o.probability);
        if (r.plane_alternative) r.inaccurate = disagreement(*r.refined, *r.plane_alternative);
    }
    if (o.use_plane) {
        if (!r.plane_alternative) return std::unexpected(Error::numerical_range);
        r.method = Method::reduced_plane;
        r.evidence = *rates::interpret(*r.plane_alternative, o.probability);
    }
    const double h = tails * r.sigma_time_s;
    r.window = {std::min(r.mean_time_s - h, p->linear_time - tails * p->linear_width),
                std::max(r.mean_time_s + h, p->linear_time + tails * p->linear_width)};
    r.extended = (r.window.end_s - r.window.begin_s) / p->period;
    r.offset = std::max(-r.window.begin_s, r.window.end_s) / p->period;
    return r;
}
} // namespace conjkit::hall
