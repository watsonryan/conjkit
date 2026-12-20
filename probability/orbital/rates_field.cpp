/**
 * @file rates_field.cpp
 * @brief Condition joint Gaussian states, propagate ballistic arcs and prepare the sphere field.
 * @author Watson
 */
#include "rates_field.hpp"
#include "rates_math.hpp"
#include "orbital_metric.hpp"

#include <algorithm>
#include <cmath>

namespace conjkit::rates {
namespace {
using detail::add;
using detail::dot;
using detail::factor;
using detail::finite;
using detail::product;
using detail::transpose;

/**
 * @brief Compute a cross product.
 * @param a First vector.
 * @param b Second vector.
 * @return Right-handed product.
 */
Vec3 cross(Vec3 a, Vec3 b) noexcept {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/**
 * @brief Invert an accepted lower triangular factor by forward substitution.
 * @param l Position covariance square root.
 * @return Map from position residuals to standardized coordinates.
 */
Covariance3 whitening(const Covariance3& l) noexcept {
    Covariance3 w{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j <= i; ++j) {
            double value = i == j ? 1. : 0.;
            for (int k = j; k < i; ++k)
                value = std::fma(-l[i][k], w[k][j], value);
            w[i][j] = value / l[i][i];
        }
    return w;
}

/// @brief Retain the principal directions of a narrow position distribution when whitening.
/// @param basis Orthonormal eigenvectors and positive variances.
/// @return Inverse square root times the principal rotation.
Covariance3 whitening(const PositionBasis& basis) noexcept {
    auto result = basis.axes;
    for (unsigned i = 0; i < 3; ++i) {
        const double sigma = std::sqrt(basis.variance_m2[i]);
        for (auto& coefficient : result[i])
            coefficient /= sigma;
    }
    return result;
}

/**
 * @brief Propagate the epoch joint Gaussian using the ballistic error transition.
 * @param arc Initial distribution and deterministic mean acceleration.
 * @param t Elapsed SI seconds.
 * @return Propagated joint Gaussian before conditioning.
 */
Gaussian propagate(const Arc& arc, double t) noexcept {
    auto state = arc.epoch;
    state.mean.position_m =
        add(state.mean.position_m, t, add(state.mean.velocity_mps, .5 * t, arc.acceleration_mps2));
    state.mean.velocity_mps = add(state.mean.velocity_mps, t, arc.acceleration_mps2);
    const auto& b = arc.epoch.velocity_position_m2ps;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double c = state.velocity_m2ps2[i][j];
            state.position_m2[i][j] =
                std::fma(t, std::fma(t, c, b[i][j] + b[j][i]), state.position_m2[i][j]);
            state.velocity_position_m2ps[i][j] = std::fma(t, c, b[i][j]);
        }
    return state;
}
} // namespace

namespace detail {
std::expected<Covariance3, Error> factor(const Covariance3& a, bool semidefinite) noexcept {
    if (!finite(a) || transpose(a) != a) return std::unexpected(Error::covariance);
    Covariance3 l{};
    const double largest = std::max({a[0][0], a[1][1], a[2][2]});
    for (int j = 0; j < 3; ++j) {
        for (int i = j; i < 3; ++i) {
            double d = a[i][j];
            for (int k = 0; k < j; ++k)
                d = std::fma(-l[i][k], l[j][k], d);
            if (!std::isfinite(d)) return std::unexpected(Error::covariance);
            if (i == j) {
                if (d == 0 && semidefinite) continue;
                if (!(d > 1e-12 * largest && d > 0)) return std::unexpected(Error::covariance);
                l[i][j] = std::sqrt(d);
            } else if (l[j][j] > 0)
                l[i][j] = d / l[j][j];
            else if (d != 0)
                return std::unexpected(Error::covariance);
        }
    }
    return l;
}

std::expected<Field, Error> prepare(const Flow& flow, double radius, const Arc* arc,
                                    bool conditional_limit) noexcept {
    if (!(radius > 0) || !std::isfinite(radius) || !finite(flow.mean.position_m) ||
        !finite(flow.mean.velocity_mps))
        return std::unexpected(Error::invalid_input);
    Covariance3 w{};
    double log_determinant{};
    if (flow.cara) {
        for (const auto variance : flow.cara->variance_m2) {
            if (!(variance > 0.) || !std::isfinite(variance))
                return std::unexpected(Error::covariance);
            log_determinant -= .5 * std::log(variance);
        }
        w = whitening(*flow.cara);
    } else {
        const auto l = factor(flow.position_m2, false);
        if (!l) return std::unexpected(Error::covariance);
        w = whitening(*l);
    }
    const auto noise = factor(flow.residual_m2ps2, true);
    if ((!flow.cara && !noise) || !finite(flow.velocity_position_m2ps) ||
        !finite(flow.residual_m2ps2) || transpose(flow.residual_m2ps2) != flow.residual_m2ps2)
        return std::unexpected(Error::covariance);
    const auto b = product(flow.velocity_position_m2ps, transpose(w));
    const auto wb = product(w, b);
    const auto velocity = apply_map(w, flow.mean.velocity_mps);
    Field f{};
    f.frequency = norm(velocity) + magnitude(wb);
    f.center = apply_map(w, flow.mean.position_m);
    f.origin = add(flow.mean.velocity_mps, -1., apply_map(b, f.center));
    f.noise = flow.cara ? flow.residual_m2ps2 : *noise;
    f.deterministic = flow.residual_m2ps2 == Covariance3{};
    f.change = product(b, w);
    f.sphere = w;
    f.log_factor = 2 * std::log(radius) - 1.5 * log_tau + log_determinant;
    for (int i = 0; i < 3; ++i) {
        if (!flow.cara) f.log_factor += std::log(w[i][i]);
        f.center[i] = -f.center[i];
        for (int j = 0; j < 3; ++j) {
            f.change[i][j] *= radius;
            f.sphere[i][j] *= radius;
        }
    }
    double spread = noise ? magnitude(*noise) : 0.;
    if (flow.cara) {
        f.cara_velocity = flow.mean.velocity_mps;
        f.conditional_limit = conditional_limit;
        if (!noise) {
            // A rejected Cholesky pivot need not be negative. The largest
            // eigenvalue bounds the radial variance even for singular noise.
            const auto basis = detail::principal(f.noise);
            if (!basis) return std::unexpected(basis.error());
            const auto& values = basis->variance_m2;
            f.deterministic = values.back() <= 0.;
            if (!f.deterministic) spread = std::sqrt(values.back());
            if (values.front() < 0. && values.back() > 0.) {
                f.mixed = true;
                // The pole has the isolated sign. Each meridian has two variance zeros.
                f.axis = basis->axes[values[1] <= 0. ? 2 : 0];
            }
        }
        if (f.deterministic && !conditional_limit) {
            f.origin = flow.mean.velocity_mps;
            f.change = {};
        }
    }
    const double speed = norm(f.origin);
    if (!std::isfinite(speed) || !std::isfinite(f.frequency) || !finite(f.center) ||
        !finite(f.change) || !finite(f.sphere) || !std::isfinite(f.log_factor))
        return std::unexpected(Error::numerical_range);
    // Isolate the narrow layer where dispersion smooths the positive part
    // of the inward speed. At its edges the drift exceeds ten standard
    // deviations when the velocity gradient satisfies this bound.
    f.split = magnitude(f.change) < .1 * speed && spread < .075 * speed;
    if (f.split) f.transition = 16 * spread / speed;

    if (!f.mixed || f.split) {
        f.axis = {1, 0, 0};
        if (speed > 0)
            for (int i = 0; i < 3; ++i)
                f.axis[i] = -f.origin[i] / speed;
    }
    f.tangent = cross(f.axis, std::abs(f.axis[0]) < .8 ? Vec3{1, 0, 0} : Vec3{0, 1, 0});
    const double length = norm(f.tangent);
    for (auto& x : f.tangent)
        x /= length;
    f.normal = cross(f.axis, f.tangent);
    if (arc) {
        if (!finite(arc->acceleration_mps2)) return std::unexpected(Error::invalid_input);
        Expansion e{};
        e.velocity = velocity;
        e.acceleration = apply_map(w, arc->acceleration_mps2);
        e.second = product(product(w, arc->epoch.velocity_m2ps2), transpose(w));
        for (int i = 0; i < 3; ++i) {
            e.log_first += 2 * wb[i][i];
            e.log_second += e.second[i][i];
            for (int j = 0; j < 3; ++j) {
                e.first[i][j] = wb[i][j] + wb[j][i];
                e.log_second -= .5 * e.first[i][j] * e.first[i][j];
            }
        }
        e.straight = arc->acceleration_mps2 == Vec3{} && arc->epoch.velocity_m2ps2 == Covariance3{};
        f.expansion = e;
    }
    return f;
}
} // namespace detail

/// @brief Accumulate covariance and angular diagnostics across segments.
void Remediation::merge(const Remediation& other) noexcept {
    evaluations += other.evaluations;
    clipped += other.clipped;
    nonpositive_directions += other.nonpositive_directions;
    negative_directions += other.negative_directions;
    floor_m2 = std::max(floor_m2, other.floor_m2);
    precision_clipped += other.precision_clipped;
    precision_floor_per_m2 = std::max(precision_floor_per_m2, other.precision_floor_per_m2);
    if (other.minimum_eigenvalue_m2 &&
        (!minimum_eigenvalue_m2 || *other.minimum_eigenvalue_m2 < *minimum_eigenvalue_m2))
        minimum_eigenvalue_m2 = other.minimum_eigenvalue_m2;
}

/// @brief Convert a marginal velocity covariance into a conditional covariance.
std::expected<Flow, Error> condition(const Gaussian& state) noexcept {
    if (!finite(state.mean.position_m) || !finite(state.mean.velocity_mps))
        return std::unexpected(Error::invalid_input);
    auto l = factor(state.position_m2, false);
    if (!l || !finite(state.velocity_position_m2ps) || !finite(state.velocity_m2ps2) ||
        transpose(state.velocity_m2ps2) != state.velocity_m2ps2)
        return std::unexpected(Error::covariance);
    const auto u = product(state.velocity_position_m2ps, transpose(whitening(*l)));
    auto residual = state.velocity_m2ps2;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j <= i; ++j)
            residual[i][j] = residual[j][i] = state.velocity_m2ps2[i][j] - dot(u[i], u[j]);
    if (!factor(residual, true)) return std::unexpected(Error::covariance);
    return Flow{state.mean, state.position_m2, state.velocity_position_m2ps, residual};
}

/// @brief Preserve the velocity blocks and floor only the relative position eigenvalues.
std::expected<Flow, Error> condition_orbital(const Gaussian& state, double radius_m,
                                             Conditioning policy,
                                             Remediation& diagnostics) noexcept {
    if (!(radius_m > 0.) || !std::isfinite(radius_m)) return std::unexpected(Error::invalid_input);
    if (policy == Conditioning::strict) return condition(state);
    if (policy != Conditioning::cara || !finite(state.mean.position_m) ||
        !finite(state.mean.velocity_mps))
        return std::unexpected(Error::invalid_input);
    if (!finite(state.velocity_position_m2ps) || !finite(state.velocity_m2ps2) ||
        transpose(state.velocity_m2ps2) != state.velocity_m2ps2)
        return std::unexpected(Error::covariance);
    auto position = state.position_m2;
    const auto basis = detail::orbital_metric(position, radius_m, diagnostics);
    if (!basis) return std::unexpected(basis.error());
    const auto u = product(state.velocity_position_m2ps, transpose(whitening(*basis)));
    auto residual = state.velocity_m2ps2;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j <= i; ++j)
            residual[i][j] = residual[j][i] = state.velocity_m2ps2[i][j] - dot(u[i], u[j]);
    if (!finite(residual)) return std::unexpected(Error::numerical_range);
    return Flow{state.mean, position, state.velocity_position_m2ps, residual, *basis};
}

/// @brief Preserve both marginal blocks and velocity-position dependence on a ballistic arc.
std::expected<Gaussian, Error> gaussian_at(const Arc& arc, double time_s) noexcept {
    const auto epoch = condition(arc.epoch);
    if (!epoch) return std::unexpected(epoch.error());
    if (!std::isfinite(time_s) || !finite(arc.acceleration_mps2))
        return std::unexpected(Error::invalid_input);
    const auto state = propagate(arc, time_s);
    const auto valid = condition(state);
    if (!valid) return std::unexpected(valid.error());
    return state;
}

/// @brief Check the full epoch distribution before evaluating a propagated field.
std::expected<Flow, Error> state_at(const Arc& arc, double time_s) noexcept {
    const auto state = condition(arc.epoch);
    if (!state) return std::unexpected(state.error());
    if (!std::isfinite(time_s) || !finite(arc.acceleration_mps2))
        return std::unexpected(Error::invalid_input);
    return condition(propagate(arc, time_s));
}

/// @brief Check the epoch covariance before any propagation, including off-epoch windows.
std::expected<History, Error> integrate(Arc arc, Window window, double radius_m, Options options) {
    const auto epoch = condition(arc.epoch);
    if (!epoch) return std::unexpected(epoch.error());
    if (!finite(arc.acceleration_mps2)) return std::unexpected(Error::invalid_input);
    return integrate([&arc](double t) { return condition(propagate(arc, t)); }, window, radius_m,
                     options);
}
} // namespace conjkit::rates
