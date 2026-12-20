/**
 * @file hall.cpp
 * @brief Peak-overlap geometry and time-reduced and time-resolved Hall calculations.
 * @author Watson
 */
#include <conjkit/hall.hpp>
#include <conjkit/pc.hpp>
#include "hall_orbit.hpp"
#include "hall_surface.hpp"
#include "orbital_metric.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>

namespace conjkit::hall {
namespace {
using namespace detail;
/// @brief Normal quantile for a two-sided excluded mass of 1e-16.
constexpr double tails = 8.304785425194114;
/// @brief A row of the correlated pair's Cartesian state or Jacobian.
using Row = std::array<double, 12>;
/// @brief Joint uncertainty factor.
using Joint = std::array<Row, 12>;
/// @brief Map from twelve standardized errors to six state components.
using Map = std::array<Row, 6>;

/// @brief Dot product of two rows of the joint error map.
/// @param a First twelve-vector.
/// @param b Second twelve-vector.
/// @return Scalar product.
double inner(const Row& a, const Row& b) noexcept {
    double sum = 0.;
    for (int i = 0; i < 12; ++i)
        sum = std::fma(a[i], b[i], sum);
    return sum;
}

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

/// @brief Inverse covariance and natural log determinant of the relative position.
struct Metric {
    Covariance3 precision{}; ///< Inverse position covariance.
    double log_det{};        ///< Natural logarithm of the position determinant in SI units.
};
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

/// @brief Initial elements and the map from standardized errors to orbital elements.
struct Orbit {
    Elements epoch{};  ///< Orbital elements at the nominal state.
    Map uncertainty{}; ///< Derivatives relative to joint Gaussian coordinates.
};
/// @brief Pair with precomputed epoch derivatives and rectilinear diagnostics.
struct Pair {
    rates::Remediation&
        diagnostics;            ///< Caller-owned accumulator shared by all temporary peak searches.
    rates::Conditioning policy; ///< Strict validation or CARA covariance treatment.
    bool independent;           ///< True when the two objects have no cross-covariance.
    bool ephemeris;             ///< The ephemeris variant omits the standalone inverse-sum floor.
    std::array<Orbit, 2> orbits{}; ///< Primary and secondary orbital states.
    double mu{};                   ///< Gravitational parameter in SI units.
    double radius{};               ///< Combined radius in meters.
    double period{};               ///< Lesser orbital period in seconds.
    double linear_time{};          ///< Rectilinear density peak offset.
    double linear_width{};         ///< Rectilinear standard deviation of time.
    double linear_q{}; ///< Minimum of the rectilinear negative twice log density up to a constant.
    double speed{};    ///< Epoch relative speed.
};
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

/// @brief Establish the two epoch charts and a rectilinear estimate for the density peak.
/// @param e Common epoch encounter in SI units.
/// @param policy Covariance policy for all evaluations.
/// @param[in,out] diagnostics Accumulate all conditioning decisions during the calculation.
/// @param ephemeris Optional joint factor for an ephemeris evaluation at a prescribed epoch.
/// @return Prepared orbital distributions or a validation error.
std::expected<Pair, Error> initialize(const Encounter& e, rates::Conditioning policy,
                                      rates::Remediation& diagnostics,
                                      const Joint* ephemeris = nullptr) noexcept {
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
    const auto r = minus(e.secondary.position_m, e.primary.position_m);
    const auto v = minus(e.secondary.velocity_mps, e.primary.velocity_mps);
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
    const auto miss = minus(r, scale(v, -p.linear_time));
    p.linear_q = dot(miss, map(m->precision, miss)) + m->log_det;
    if (!std::isfinite(p.linear_q) || !std::isfinite(p.linear_width))
        return std::unexpected(Error::numerical_range);
    return p;
}

/// @brief One local expansion of the Gaussian relative distribution.
struct Local {
    Overlap value{}; ///< Public moments and overlap diagnostics.
    Metric weight{}; ///< Metric of the relative position.
    double q{};      ///< Negative twice log density up to a constant.
    double time{};   ///< Epoch offset.
};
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
    const auto spectrum = encounter::detail::symmetric_eigen(sum);
    if (!spectrum) return std::unexpected(Error::numerical_range);
    const auto center = minus(primary, scale(displacement, -1.));
    Vec3 delta{};
    for (int k = 0; k < 3; ++k) {
        if (spectrum->values[k] >= floor) continue;
        ++p.diagnostics.precision_clipped;
        const auto& axis = spectrum->axes[k];
        const double size = (spectrum->values[k] / floor - 1.) * dot(axis, center);
        delta = minus(delta, scale(axis, -size));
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

/// @brief Iterate the minimum-norm Gaussian displacement satisfying coincident positions.
/// @param p Prepared pair.
/// @param t Requested epoch offset.
/// @param limit Maximum number of evaluations.
/// @param nominal Evaluate the unshifted linearization alone for a coarse survey.
/// @return Effective relative Gaussian or a typed failure.
std::expected<Local, Error> local(const Pair& p, double t, unsigned limit,
                                  bool nominal = false) noexcept {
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
            const auto multiplier = minus(w, scale(adjustment[j / 6], -1.));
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

/// @brief Three density evaluations around a local minimum.
struct Peak {
    Local center{};                          ///< Nominal expansion point.
    std::array<rates::Gaussian, 3> states{}; ///< Equally spaced local Gaussian samples.
    double step{};                           ///< Time separation.
    double sigma{};                          ///< Curvature-derived time scale.
    unsigned iterations{};                   ///< Maximum overlap iterations.
};
/// @brief Find the local density maximum through successive parabolic fits.
/// @param p Prepared orbit pair.
/// @param limit Maximum overlap iterations per epoch.
/// @param nominal Use unshifted linearizations for an initial survey.
/// @return Local peak geometry and adjacent samples or a search error.
std::expected<Peak, Error> peak(const Pair& p, unsigned limit, bool nominal = false) noexcept {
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
    const auto v =
        minus(g.mean.velocity_mps, map(g.velocity_position_m2ps, map(point.weight.precision, r)));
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

/// @brief Convert an underlying surface error to a Hall failure.
/// @param error Failure from the angular kernel.
/// @return Corresponding Hall error.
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
/// @brief Symmetric fractional discrepancy, defined at a pair of zero estimates.
/// @param a First nonnegative estimate.
/// @param b Second nonnegative estimate.
/// @return Difference divided by the mean.
double disagreement(double a, double b) noexcept {
    return a == b ? 0. : std::abs(a - b) / std::midpoint(a, b);
}

/// @brief Validate shared settings and prevent ignored time controls.
/// @param o Caller-supplied controls.
/// @param integral True for the three-dimensional integral.
/// @return True for admissible and compatible controls.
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
} // namespace

/// @brief Keep orbital ephemeris conditioning separate from the general Hall calculations.
std::expected<Overlap, Error> detail::ephemeris_overlap(const Encounter& encounter,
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

/// @brief Compute the orbital point of peak overlap at one epoch.
std::expected<Overlap, Error> overlap(const Encounter& encounter, double time_s,
                                      unsigned max_iterations,
                                      rates::Conditioning conditioning) noexcept {
    if (!std::isfinite(time_s) || !max_iterations || max_iterations > 1024)
        return std::unexpected(Error::invalid_input);
    rates::Remediation diagnostics{};
    const auto p = initialize(encounter, conditioning, diagnostics);
    if (!p) return std::unexpected(p.error());
    auto state = local(*p, time_s, max_iterations);
    if (!state) return std::unexpected(state.error());
    state->value.remediation = diagnostics;
    return state->value;
}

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

namespace {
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
