/**
 * @file hall_overlap.cpp
 * @brief Joint orbit preparation and the most probable common position at a given epoch.
 * @author Watson
 */
#include "hall_overlap.hpp"
#include "orbital_metric.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace conjkit::hall {
namespace detail {
namespace {
/// @brief Factor the complete joint Cartesian error distribution.
/// @param e Common-epoch encounter with primary-secondary cross block.
/// @return Lower square root of the joint covariance or a validation error.
std::expected<Joint, Error> factor(const Encounter& e) noexcept {
    Joint a{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            a[i][j] = e.primary_covariance[i][j];
            a[i + 6][j + 6] = e.secondary_covariance[i][j];
            a[i][j + 6] = a[j + 6][i] = e.cross_covariance[i][j];
        }
    Joint l{};
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j <= i; ++j) {
            double x = a[i][j];
            if (!std::isfinite(x) || x != a[j][i]) return std::unexpected(Error::covariance);
            for (int k = 0; k < j; ++k)
                x = std::fma(-l[i][k], l[j][k], x);
            if (i == j) {
                if (!(x >= 0) || !std::isfinite(x)) return std::unexpected(Error::covariance);
                l[i][i] = std::sqrt(x);
            } else if (l[j][j] > 0)
                l[i][j] = x / l[j][j];
            else if (x != 0)
                return std::unexpected(Error::covariance);
        }
    return l;
}

/// @brief Compute the inverse from the whitened basis via triangular solves.
/// @param a Positive definite position covariance.
/// @return Precision and log determinant or a covariance error.
std::expected<Metric, Error> metric(const Covariance3& a) noexcept {
    Covariance3 l{}, w{};
    Metric result{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j <= i; ++j) {
            double x = a[i][j];
            for (int k = 0; k < j; ++k)
                x = std::fma(-l[i][k], l[j][k], x);
            if (i == j) {
                if (!(x > 0) || !std::isfinite(x)) return std::unexpected(Error::covariance);
                l[i][i] = std::sqrt(x);
                result.log_det += std::log(x);
            } else
                l[i][j] = x / l[j][j];
        }
        for (int j = 0; j <= i; ++j) {
            double x = i == j ? 1. : 0.;
            for (int k = j; k < i; ++k)
                x = std::fma(-l[i][k], w[k][j], x);
            w[i][j] = x / l[i][i];
        }
    }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                result.precision[i][j] = std::fma(w[k][i], w[k][j], result.precision[i][j]);
    return result;
}

/// @brief Construct Cartesian covariance blocks from square-root rows.
/// @param state Relative mean state.
/// @param transform Map from standardized joint errors to the relative state.
/// @return Relative covariance blocks and mean.
rates::Gaussian distribution(CartesianState state, const Map& transform) noexcept {
    rates::Gaussian g{};
    g.mean = state;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            g.position_m2[i][j] = inner(transform[i], transform[j]);
            g.velocity_position_m2ps[i][j] = inner(transform[i + 3], transform[j]);
            g.velocity_m2ps2[i][j] = inner(transform[i + 3], transform[j + 3]);
        }
    return g;
}

/// @brief Invert a floored metric directly on its orthonormal axes.
/// @param basis Principal variances and unit axes after conditioning.
/// @return Inverse position covariance and log determinant.
Metric principal_metric(const rates::PositionBasis& basis) noexcept {
    Metric m{};
    for (unsigned k = 0; k < 3; ++k) {
        m.log_det += std::log(basis.variance_m2[k]);
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j <= i; ++j)
                m.precision[i][j] = m.precision[j][i] = std::fma(
                    basis.axes[k][i] / basis.variance_m2[k], basis.axes[k][j], m.precision[i][j]);
    }
    return m;
}

/// @brief Compute the relative position metric without modifying the propagated covariance.
/// @param p Prepared encounter and conditioning rules.
/// @param position Original relative position block in square meters.
/// @return The inverse and log determinant, or a failed covariance check.
std::expected<Metric, Error> position_metric(const Pair& p, Covariance3 position) noexcept {
    if (p.policy == rates::Conditioning::strict) return metric(position);
    const auto basis = rates::detail::orbital_metric(position, p.radius, p.diagnostics);
    if (!basis) return std::unexpected(Error::covariance);
    return principal_metric(*basis);
}
} // namespace

std::expected<Pair, Error> initialize(const Encounter& e, rates::Conditioning policy,
                                      rates::Remediation& diagnostics,
                                      const Joint* ephemeris) noexcept {
    if (!(e.radius_m > 0) || !std::isfinite(e.radius_m) || !pc::valid_policy(policy))
        return std::unexpected(Error::invalid_input);
    const auto l = ephemeris ? std::expected<Joint, Error>{*ephemeris} : factor(e);
    if (!l) return std::unexpected(l.error());
    Pair p{diagnostics, policy, e.cross_covariance == Matrix6{}, ephemeris != nullptr};
    p.mu = e.mu_m3_s2;
    p.radius = e.radius_m;
    for (int b = 0; b < 2; ++b) {
        auto& orbit = p.orbits[b];
        const auto el = orbit_elements(b ? e.secondary : e.primary, p.mu);
        if (!el) return std::unexpected(el.error());
        orbit.epoch = *el;
        const auto epoch = cartesian(*el, 0., p.mu);
        if (!epoch) return std::unexpected(epoch.error());
        const auto inv = inverse(epoch->jacobian);
        if (!inv) return std::unexpected(inv.error());
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 12; ++j)
                for (int k = 0; k < 6; ++k)
                    orbit.uncertainty[i][j] =
                        std::fma((*inv)[i][k], (*l)[6 * b + k][j], orbit.uncertainty[i][j]);
    }
    if (ephemeris) return p;
    p.period = turn / std::max(p.orbits[0].epoch.values[0], p.orbits[1].epoch.values[0]);
    const auto r = difference(e.secondary.position_m, e.primary.position_m);
    const auto v = difference(e.secondary.velocity_mps, e.primary.velocity_mps);
    Map relative{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 12; ++j)
            relative[i][j] = (*l)[i + 6][j] - (*l)[i][j];
    const auto m = position_metric(p, distribution({r, v}, relative).position_m2);
    if (!m) return std::unexpected(m.error());
    const auto w = map(m->precision, v);
    const double frequency2 = dot(v, w);
    p.speed = norm(v);
    if (frequency2 > 0) {
        p.linear_time = -dot(r, w) / frequency2;
        p.linear_width = 1. / std::sqrt(frequency2);
    } else
        p.linear_width = p.period / 16.;
    const auto miss = difference(r, scale(v, -p.linear_time));
    p.linear_q = dot(miss, map(m->precision, miss)) + m->log_det;
    if (!std::isfinite(p.linear_q) || !std::isfinite(p.linear_width))
        return std::unexpected(Error::numerical_range);
    return p;
}

namespace {
/// @brief Construct a projected Newton step for a slowly converging constrained minimum.
/// @param p Prepared joint state.
/// @param t Requested epoch in seconds.
/// @param shift Current standardized errors.
/// @param d Position and velocity derivatives with respect to those errors.
/// @param w Position constraint multipliers at the current linearization.
/// @param m Position metric defining the normal projection.
/// @param update Minimum-norm linearized displacement.
/// @return A trust-region correction, or the original step if a trial orbit leaves its chart.
Row accelerate(const Pair& p, double t, const Row& shift, const Map& d, Vec3 w, const Metric& m,
               Row update) noexcept {
    // The tangent Hessian equals I plus the constraint Hessians weighted by
    // their multipliers. Differentiate the analytic orbital Jacobians, avoiding
    // second differences of absolute geocentric coordinates.
    Joint h{}, tangent{};
    constexpr double eps = .001;
    for (int i = 0; i < 12; ++i) {
        const Vec3 column{d[0][i], d[1][i], d[2][i]};
        const auto weighted = map(m.precision, column);
        for (int j = 0; j < 12; ++j)
            tangent[i][j] = (i == j ? 1. : 0.) - dot(weighted, {d[0][j], d[1][j], d[2][j]});
        for (int b = 0; b < 2; ++b) {
            const auto& orbit = p.orbits[b];
            auto a = orbit.epoch, c = orbit.epoch;
            for (int k = 0; k < 6; ++k) {
                const double center = a.values[k] + inner(orbit.uncertainty[k], shift);
                a.values[k] = center - eps * orbit.uncertainty[k][i];
                c.values[k] = center + eps * orbit.uncertainty[k][i];
            }
            const auto lo = cartesian(a, t, p.mu), hi = cartesian(c, t, p.mu);
            if (!lo || !hi) return update;
            for (int k = 0; k < 6; ++k) {
                double coefficient{};
                for (int axis = 0; axis < 3; ++axis)
                    coefficient += w[axis] * (hi->jacobian[axis][k] - lo->jacobian[axis][k]);
                coefficient *= (b ? 1. : -1.) / (2 * eps);
                for (int j = 0; j < 12; ++j)
                    h[i][j] += coefficient * orbit.uncertainty[k][j];
            }
        }
    }
    Row normal{}, rhs{}, bend{};
    Joint projected{}, a{}, basis{};
    for (int i = 0; i < 12; ++i) {
        normal[i] = update[i] - inner(tangent[i], update);
        for (int j = 0; j < i; ++j)
            h[i][j] = h[j][i] = std::midpoint(h[i][j], h[j][i]);
    }
    for (int i = 0; i < 12; ++i) {
        bend[i] = inner(h[i], normal);
        for (int j = 0; j < 12; ++j)
            projected[i][j] = inner(tangent[i], h[j]);
    }
    for (int i = 0; i < 12; ++i) {
        rhs[i] = update[i] - normal[i] - inner(tangent[i], bend);
        basis[i][i] = 1;
        for (int j = 0; j <= i; ++j)
            a[i][j] = a[j][i] = inner(projected[i], tangent[j]) + (i == j ? 1. : 0.);
    }
    // Orthogonal Jacobi rotations expose small and negative tangent curvatures.
    for (int pass = 0; pass < 18; ++pass) {
        bool changed = false;
        for (int i = 0; i < 12; ++i)
            for (int j = 0; j < i; ++j) {
                const double off = a[i][j];
                if (std::abs(off) < 1e-13 * (1 + std::abs(a[i][i]) + std::abs(a[j][j]))) continue;
                changed = true;
                const double ratio = (a[j][j] - a[i][i]) / (2 * off);
                const double tau =
                    std::copysign(1., ratio) / (std::abs(ratio) + std::hypot(1., ratio));
                const double c = 1. / std::hypot(1., tau), s = c * tau;
                a[i][i] -= tau * off;
                a[j][j] += tau * off;
                a[i][j] = a[j][i] = 0.;
                for (int k = 0; k < 12; ++k) {
                    if (k != i && k != j) {
                        const double x = a[i][k], y = a[j][k];
                        a[i][k] = a[k][i] = c * x - s * y;
                        a[j][k] = a[k][j] = s * x + c * y;
                    }
                    const double x = basis[i][k], y = basis[j][k];
                    basis[i][k] = c * x - s * y;
                    basis[j][k] = s * x + c * y;
                }
            }
        if (!changed) break;
    }
    const double radius = .3 * (1 + std::sqrt(inner(shift, shift)));
    Row step{};
    for (int i = 0; i < 12; ++i) {
        const double drive = inner(rhs, basis[i]);
        double coefficient = drive / std::max(1e-8, std::abs(a[i][i]));
        if (a[i][i] < -1e-6 && std::abs(drive) > 1e-8)
            coefficient = std::copysign(std::max(std::abs(coefficient), radius * .5), drive);
        for (int k = 0; k < 12; ++k)
            step[k] += coefficient * basis[i][k];
    }
    const double factor = radius / std::max(radius, std::sqrt(inner(step, step)));
    for (int i = 0; i < 12; ++i)
        step[i] = normal[i] + step[i] * factor;
    return step;
}

/// @brief Displacement of the common point caused solely by clipping its precision.
/// @details PeakOverlapPos uses the same numeric cutoff for precision and variance in
/// kilometer coordinates. Conversion to inverse square meters takes a second factor of 1e-6.
/// @param p Independent encounter and diagnostics.
/// @param basis Primary and secondary position bases.
/// @param primary Linearized primary position in meters.
/// @param displacement Primary displacement to the unadjusted overlap point.
/// @return Additions to the two displacement multipliers, or an unresolved precision.
std::expected<std::array<Vec3, 2>, Error>
precision_adjustment(const Pair& p, const std::array<rates::PositionBasis, 2>& basis, Vec3 primary,
                     Vec3 displacement) noexcept {
    std::array<Vec3, 2> adjustment{};
    const double floor = p.diagnostics.floor_m2 * 1.e-12;
    p.diagnostics.precision_floor_per_m2 = floor;
    // The smallest eigenvalue of the sum is at least the sum of the individual minima.
    if (1. / basis[0].variance_m2.back() + 1. / basis[1].variance_m2.back() >= floor)
        return adjustment;
    const auto first = principal_metric(basis[0]).precision;
    const auto second = principal_metric(basis[1]).precision;
    Covariance3 sum{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            sum[i][j] = first[i][j] + second[i][j];
    const auto spectrum = numerics::symmetric_eigen(sum);
    if (!spectrum) return std::unexpected(Error::numerical_range);
    const auto center = difference(primary, scale(displacement, -1.));
    Vec3 delta{};
    for (int k = 0; k < 3; ++k) {
        if (spectrum->values[k] >= floor) continue;
        ++p.diagnostics.precision_clipped;
        const auto& axis = spectrum->axes[k];
        const double size = (spectrum->values[k] / floor - 1.) * dot(axis, center);
        delta = difference(delta, scale(axis, -size));
    }
    // The first six relative Jacobian columns carry a minus sign.
    adjustment[0] = map(first, delta);
    adjustment[1] = scale(map(second, delta), -1.);
    return adjustment;
}

/// @brief Compute independent displacement multipliers at the overlap point.
/// @details For independent objects their marginal Jacobians occupy disjoint columns.
/// The common displacement multiplier is (A1 + A2)^-1 times separation when the
/// sum of the inverse marginal covariances needs no further conditioning.
/// @param p Encounter, conditioning policy and audit.
/// @param d Relative state Jacobian on standardized errors.
/// @param g Unmodified Cartesian distribution at this iteration.
/// @param primary Linearized inertial primary position.
/// @param[out] adjustment Additional multiplier terms if the common precision changes.
/// @return Metric for the current overlap iteration, or an unresolved covariance.
std::expected<Metric, Error> overlap_metric(const Pair& p, const Map& d, const rates::Gaussian& g,
                                            Vec3 primary,
                                            std::array<Vec3, 2>& adjustment) noexcept {
    if (p.policy == rates::Conditioning::strict || !p.independent)
        return position_metric(p, g.position_m2);
    const auto clipped = p.diagnostics.clipped;
    std::array<Covariance3, 2> marginals{};
    std::array<rates::PositionBasis, 2> basis{};
    Covariance3 sum{};
    for (unsigned b = 0; b < 2; ++b) {
        auto& marginal = marginals[b];
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j <= i; ++j) {
                double value{};
                for (unsigned k = 6 * b; k < 6 * b + 6; ++k)
                    value = std::fma(d[i][k], d[j][k], value);
                marginal[i][j] = marginal[j][i] = value;
            }
        const auto spectrum = rates::detail::orbital_metric(marginal, p.radius, p.diagnostics);
        if (!spectrum) return std::unexpected(Error::covariance);
        basis[b] = *spectrum;
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j)
                sum[i][j] += marginal[i][j];
    }
    const auto m = metric(clipped == p.diagnostics.clipped ? g.position_m2 : sum);
    if (!m || p.ephemeris) return m;
    const auto delta = precision_adjustment(
        p, basis, primary, map(marginals[0], map(m->precision, g.mean.position_m)));
    if (!delta) return std::unexpected(delta.error());
    adjustment = *delta;
    return m;
}
} // namespace

std::expected<Local, Error> local(const Pair& p, double t, unsigned limit, bool nominal) noexcept {
    Row shift{};
    double prior = std::numeric_limits<double>::infinity();

    for (unsigned it = 1; it <= limit; ++it) {
        Map d{};
        Vector6 delta{};
        Vec3 primary{};
        for (int b = 0; b < 2; ++b) {
            const auto& orbit = p.orbits[b];
            auto trial = orbit.epoch;
            for (int i = 0; i < 6; ++i)
                trial.values[i] += inner(orbit.uncertainty[i], shift);
            const auto state = cartesian(trial, t, p.mu);
            if (!state) return std::unexpected(state.error());
            const double sign = b ? 1. : -1.;
            for (int i = 0; i < 6; ++i) {
                if (!b && i < 3) primary[i] = state->state[i];
                delta[i] += sign * state->state[i];
                for (int k = 0; k < 6; ++k)
                    for (int j = 0; j < 12; ++j)
                        d[i][j] = std::fma(sign * state->jacobian[i][k], orbit.uncertainty[k][j],
                                           d[i][j]);
            }
        }
        CartesianState x{};
        for (int i = 0; i < 3; ++i) {
            x.position_m[i] = delta[i] - inner(d[i], shift);
            x.velocity_mps[i] = delta[i + 3] - inner(d[i + 3], shift);
        }
        const auto g = distribution(x, d);
        if (p.independent)
            for (int i = 0; i < 3; ++i)
                for (int k = 0; k < 6; ++k)
                    primary[i] = std::fma(d[i][k], shift[k], primary[i]);
        std::array<Vec3, 2> adjustment{};
        const auto m = nominal ? position_metric(p, g.position_m2)
                               : overlap_metric(p, d, g, primary, adjustment);
        if (!m) return std::unexpected(m.error());
        const auto w = map(m->precision, x.position_m);
        const double distance = dot(w, x.position_m);
        if (!(distance >= 0) || !std::isfinite(distance))
            return std::unexpected(Error::numerical_range);
        Row update{};
        for (int j = 0; j < 12; ++j) {
            const auto multiplier = difference(w, scale(adjustment[j / 6], -1.));
            update[j] = -dot({d[0][j], d[1][j], d[2][j]}, multiplier) - shift[j];
        }
        const double residual = inner(update, update);
        if (nominal || residual < 1e-16 * (1. + distance)) {
            // The relative density uses the raw combined position block,
            // even if one of the marginal metrics changed during iteration.
            const auto density =
                !nominal && p.independent && !p.ephemeris && p.policy == rates::Conditioning::cara
                    ? position_metric(p, g.position_m2)
                    : m;
            if (!density) return std::unexpected(density.error());
            const double q = dot(map(density->precision, x.position_m), x.position_m);
            if (!(q >= 0.) || !std::isfinite(q)) return std::unexpected(Error::numerical_range);
            return Local{{g, it, q}, *density, q + density->log_det, t};
        }
        const auto step =
            it >= 6 && residual > .01 * prior ? accelerate(p, t, shift, d, w, *m, update) : update;
        prior = residual;
        for (int j = 0; j < 12; ++j)
            shift[j] += step[j];
    }
    return std::unexpected(Error::overlap);
}

/// @brief Keep orbital ephemeris conditioning separate from the general Hall calculations.
std::expected<Overlap, Error> ephemeris_overlap(const Encounter& encounter,
                                                const Matrix6& primary_root,
                                                const Matrix6& secondary_root,
                                                unsigned max_iterations,
                                                rates::Remediation& diagnostics) noexcept {
    if (!max_iterations || max_iterations > 1024 || encounter.cross_covariance != Matrix6{})
        return std::unexpected(Error::invalid_input);
    Joint roots{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            if (!std::isfinite(primary_root[i][j]) || !std::isfinite(secondary_root[i][j]))
                return std::unexpected(Error::numerical_range);
            roots[i][j] = primary_root[i][j];
            roots[i + 6][j + 6] = secondary_root[i][j];
        }
    const auto pair = initialize(encounter, rates::Conditioning::cara, diagnostics, &roots);
    if (!pair) return std::unexpected(pair.error());
    auto state = local(*pair, 0., max_iterations, max_iterations == 1);
    if (!state) return std::unexpected(state.error());
    return state->value;
}
} // namespace detail

/// @brief Compute the orbital point of peak overlap at one epoch.
std::expected<Overlap, Error> overlap(const Encounter& encounter, double time_s,
                                      unsigned max_iterations,
                                      rates::Conditioning conditioning) noexcept {
    if (!std::isfinite(time_s) || !max_iterations || max_iterations > 1024)
        return std::unexpected(Error::invalid_input);
    rates::Remediation diagnostics{};
    const auto p = detail::initialize(encounter, conditioning, diagnostics);
    if (!p) return std::unexpected(p.error());
    auto state = detail::local(*p, time_s, max_iterations);
    if (!state) return std::unexpected(state.error());
    state->value.remediation = diagnostics;
    return state->value;
}
} // namespace conjkit::hall
