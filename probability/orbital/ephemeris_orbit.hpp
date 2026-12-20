/**
 * @file ephemeris_orbit.hpp
 * @brief Five-point orbit interpolation, endpoint covariance transport and peak overlap.
 * @author Watson
 */
#pragma once
#include "hall_orbit.hpp"
#include <numeric>
#include <conjkit/ephemeris_pc.hpp>

/// @brief Internal orbital model for the complete ephemeris evaluator.
namespace conjkit::ephemeris_pc::orbit {
/// @brief Inertial Cartesian matrix in position, velocity order.
using Matrix = hall::Matrix6;
/// @brief Matrix multiplication with an optional transposed second argument.
/// @param a Left matrix.
/// @param b Right matrix.
/// @param transpose Use the transpose of b.
/// @return Dense product.
inline Matrix product(const Matrix& a, const Matrix& b, bool transpose = false) noexcept {
    Matrix result{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            for (int k = 0; k < 6; ++k)
                result[i][j] = std::fma(a[i][k], transpose ? b[j][k] : b[k][j], result[i][j]);
    return result;
}
/// @brief Small signed time from a nearby origin without subtracting signed absolute epochs.
/// @param t Requested epoch.
/// @param origin Local time origin.
/// @return Offset in seconds.
inline double offset(Instant t, Instant origin) noexcept {
    if (t < origin) return -offset(origin, t);
    return (static_cast<std::uint64_t>(t.tai_ns) - static_cast<std::uint64_t>(origin.tai_ns)) *
           1.e-9;
}
/// @brief One state estimate at a requested time.
struct Estimate {
    CartesianState state{}; ///< Interpolated Cartesian position and velocity.
    Matrix covariance{};    ///< Propagated marginal uncertainty.
};
/// @brief One five-point Lagrange stencil and covariance reference epoch.
struct Anchor {
    std::span<const Sample> samples; ///< Exactly five continuous knots.
    std::array<double, 5> times{};   ///< Knot offsets from the requested integration origin.
    double epoch{};                  ///< Covariance epoch offset in seconds.
    int pole{};                      ///< Pole of the local equinoctial chart.
    Matrix inverse{};                ///< Cartesian-to-equinoctial epoch Jacobian.
    Matrix covariance{};             ///< Original inertial covariance.

    /// @brief Propagate an anchor covariance and interpolate mean state.
    /// @param t Requested offset in seconds.
    /// @param mu Gravitational parameter in cubic meters per second squared.
    /// @return Cartesian estimate or invalid orbit.
    std::expected<Estimate, rates::Error> at(double t, double mu) const noexcept {
        Estimate q{};
        const auto& ref = samples[2].state;
        // Interpolate the departure from the central tangent line. This
        // preserves constant velocity motion without subtracting two
        // large interpolated positions. The central residuals vanish.
        Vec3 displacement{}, velocity{};
        for (unsigned k = 0; k < 5; ++k) {
            if (k == 2) continue;
            double w = 1., slope = 0.;
            for (unsigned j = 0; j < 5; ++j)
                if (j != k) {
                    const double spacing = times[k] - times[j];
                    w *= (t - times[j]) / spacing;
                    slope += 1. / spacing;
                }
            const double u = t - times[k];
            const double position_weight = w * w * std::fma(-2. * slope, u, 1.);
            const double derivative_weight = w * w * u;
            const auto& s = samples[k].state;
            for (unsigned j = 0; j < 3; ++j) {
                const double dr = std::fma(times[2] - times[k], ref.velocity_mps[j],
                                           s.position_m[j] - ref.position_m[j]);
                const double dv = s.velocity_mps[j] - ref.velocity_mps[j];
                displacement[j] =
                    std::fma(position_weight, dr, std::fma(derivative_weight, dv, displacement[j]));
                velocity[j] = std::fma(w, dv, velocity[j]);
            }
        }
        for (unsigned j = 0; j < 3; ++j) {
            q.state.position_m[j] =
                ref.position_m[j] + std::fma(t - times[2], ref.velocity_mps[j], displacement[j]);
            q.state.velocity_mps[j] = ref.velocity_mps[j] + velocity[j];
        }
        const auto el = hall::detail::elements(q.state, mu, pole);
        if (!el) return std::unexpected(rates::Error::invalid_input);
        const auto map = hall::detail::cartesian(*el, 0., mu);
        if (!map) return std::unexpected(rates::Error::invalid_input);
        // Of the six equinoctial coordinates only longitude advances in
        // this dynamics model, by mean motion times elapsed seconds.
        Matrix j = map->jacobian;
        for (int k = 0; k < 6; ++k)
            j[k][0] = std::fma(t - epoch, j[k][5], j[k][0]);
        const auto transition = product(j, inverse);
        q.covariance = product(product(transition, covariance), transition, true);
        for (int k = 0; k < 6; ++k)
            for (int l = 0; l < k; ++l)
                q.covariance[k][l] = q.covariance[l][k] =
                    std::midpoint(q.covariance[k][l], q.covariance[l][k]);
        return q;
    }
};
/// @brief Prepare one time anchor without admitting gaps or large sample spacing.
/// @param track Ordered inertial source.
/// @param index Index of the covariance anchor.
/// @param start Origin of local time coordinates.
/// @param options Orbital settings and maximum spacing.
/// @return Prepared interpolation data, or an invalid orbit or short stencil.
inline std::expected<Anchor, rates::Error> anchor(Track track, std::size_t index, Instant start,
                                                  const Options& options) noexcept {
    const auto rows = track.samples;
    const auto connected = [&](std::size_t i) {
        return !rows[i].gap_before &&
               offset(rows[i].epoch, rows[i - 1].epoch) <= options.max_spacing.count() * 1.e-9;
    };
    std::size_t lo = index, hi = index;
    while (lo && lo + 4 > index && connected(lo))
        --lo;
    while (hi + 1 < rows.size() && hi < index + 4 && connected(hi + 1))
        ++hi;
    if (hi - lo < 4) return std::unexpected(rates::Error::invalid_input);
    Anchor a{};
    a.samples = rows.subspan(std::clamp(index > 1 ? index - 2 : 0, lo, hi - 4), 5);
    for (unsigned i = 0; i < 5; ++i) {
        const auto& state = a.samples[i].state;
        for (unsigned j = 0; j < 3; ++j)
            if (!std::isfinite(state.position_m[j]) || !std::isfinite(state.velocity_mps[j]))
                return std::unexpected(rates::Error::invalid_input);
        a.times[i] = offset(a.samples[i].epoch, start);
        if (i && a.times[i] <= a.times[i - 1])
            return std::unexpected(rates::Error::numerical_range);
    }
    const auto& source = rows[index];
    a.epoch = offset(source.epoch, start);
    const double mu = options.orbital->mu_m3_s2;
    const auto el = hall::detail::orbit_elements(source.state, mu);
    if (!el) return std::unexpected(rates::Error::invalid_input);
    const auto map = hall::detail::cartesian(*el, 0., mu);
    if (!map) return std::unexpected(rates::Error::invalid_input);
    const auto inverse = hall::detail::inverse(map->jacobian);
    if (!inverse) return std::unexpected(rates::Error::covariance);
    a.pole = el->pole;
    a.inverse = *inverse;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            a.covariance[i][j] = (*source.position_m2)[i][j];
            a.covariance[i + 3][j] = a.covariance[j][i + 3] = source.velocity->cross_m2ps[i][j];
            a.covariance[i + 3][j + 3] = source.velocity->marginal_m2ps2[i][j];
        }
    return a;
}
/// @brief Two adjacent anchor choices and their weighted estimate.
/// @param left Earlier anchor.
/// @param right Later anchor.
/// @param t Requested offset in seconds.
/// @param mu Gravitational parameter in SI.
/// @return Endpoint-based estimates and their convex blend.
inline std::expected<std::array<Estimate, 3>, rates::Error>
estimates(const Anchor& left, const Anchor& right, double t, double mu) noexcept {
    auto a = left.at(t, mu), b = right.at(t, mu);
    if (!a || !b) return std::unexpected(!a ? a.error() : b.error());
    Estimate q{};
    const auto f = std::clamp((t - left.epoch) / (right.epoch - left.epoch), 0., 1.);
    for (int i = 0; i < 3; ++i) {
        q.state.position_m[i] = std::lerp(a->state.position_m[i], b->state.position_m[i], f);
        q.state.velocity_mps[i] = std::lerp(a->state.velocity_mps[i], b->state.velocity_mps[i], f);
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            q.covariance[i][j] = std::lerp(a->covariance[i][j], b->covariance[i][j], f);
    return std::array{*a, *b, q};
}
/// @brief Obtain a local relative Gaussian after nonlinear overlap refinement.
/// @param a Primary interpolant.
/// @param b Secondary interpolant.
/// @param radius Combined hard-body radius in meters.
/// @param options Orbital constants and work controls.
/// @return Effective relative distribution or an explicit refinement failure.
inline std::expected<rates::Gaussian, rates::Error>
relative(const Estimate& a, const Estimate& b, double radius, const Orbital& options) noexcept {
    const hall::Encounter e{a.state, b.state, a.covariance,    b.covariance,
                            {},      radius,  options.mu_m3_s2};
    const auto q = hall::overlap(e, 0., options.iterations);
    if (!q)
        return std::unexpected(q.error() == hall::Error::covariance
                                   ? rates::Error::covariance
                                   : rates::Error::numerical_range);
    return q->state;
}
/// @brief Pair of anchors for each of two independent tracks.
struct Pair {
    Anchor first;    ///< Earlier primary sample.
    Anchor second;   ///< Later primary sample.
    Anchor third;    ///< Earlier secondary sample.
    Anchor fourth;   ///< Later secondary sample.
    double radius;   ///< Hard-body radius in meters.
    Orbital options; ///< Physical and numerical controls.
    /// @brief Compute the weighted-state rate input at an arbitrary local time.
    /// @param t Time from the current segment start in seconds.
    /// @return Blended relative state or explicit failure.
    std::expected<rates::Gaussian, rates::Error> at(double t) const noexcept {
        auto a = estimates(first, second, t, options.mu_m3_s2),
             b = estimates(third, fourth, t, options.mu_m3_s2);
        if (!a || !b) return std::unexpected(!a ? a.error() : b.error());
        return relative((*a)[2], (*b)[2], radius, options);
    }
};
} // namespace conjkit::ephemeris_pc::orbit
