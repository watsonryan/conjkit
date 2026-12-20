/**
 * @file ephemeris_covariance.hpp
 * @brief Interpolate joint position and velocity covariances with consistent derivatives.
 * @author Watson
 */
#pragma once

#include <conjkit/rates.hpp>

#include <array>
#include <limits>
#include <cmath>

/// @brief Cubic Bernstein representation of one source interval's covariance.
namespace conjkit::ephemeris_pc::covariance {
/// @brief Ordered joint covariance control matrices. The mean is handled separately.
using Controls = std::array<rates::Gaussian, 4>;

/// @brief Affine combination of the three independent covariance blocks.
/// @param a Left control.
/// @param b Right control.
/// @param u Parameter in the unit interval.
/// @return Interpolated joint covariance with an unused zero mean.
inline rates::Gaussian mix(const rates::Gaussian& a, const rates::Gaussian& b, double u) noexcept {
    rates::Gaussian out{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            out.position_m2[i][j] = std::lerp(a.position_m2[i][j], b.position_m2[i][j], u);
            out.velocity_position_m2ps[i][j] =
                std::lerp(a.velocity_position_m2ps[i][j], b.velocity_position_m2ps[i][j], u);
            out.velocity_m2ps2[i][j] = std::lerp(a.velocity_m2ps2[i][j], b.velocity_m2ps2[i][j], u);
        }
    return out;
}

/// @brief Form a joint cubic with A' = B + Bᵀ throughout, B having velocity rows.
/// @param left Earlier endpoint distribution.
/// @param right Later endpoint distribution.
/// @param h Duration of the entire source step in seconds.
/// @return Controls in ascending parameter order, pending a positivity check.
inline Controls curve(rates::Gaussian left, rates::Gaussian right, double h) noexcept {
    left.mean = right.mean = {};
    Controls p{left, mix(left, right, 1. / 3.), mix(left, right, 2. / 3.), right};
    const auto& b0 = left.velocity_position_m2ps;
    const auto& b1 = right.velocity_position_m2ps;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const double a0 = left.position_m2[i][j], a1 = right.position_m2[i][j];
            const double d0 = b0[i][j] + b0[j][i], d1 = b1[i][j] + b1[j][i];
            p[1].position_m2[i][j] = std::fma(h / 3., d0, a0);
            p[2].position_m2[i][j] = std::fma(-h / 3., d1, a1);
            // Add the symmetric 3u(1-u) correction to a linear B. The skew
            // part of B and the entire velocity covariance remain linear.
            const double correction = (a1 - a0) / h - (.5 * d0 + .5 * d1);
            p[1].velocity_position_m2ps[i][j] += correction;
            p[2].velocity_position_m2ps[i][j] += correction;
        }
    return p;
}

/// @brief Split at a normalized time and retain both exact subcurves in real arithmetic.
/// @param p Source controls.
/// @param u Normalized time within the source step.
/// @param[out] left Controls on the earlier interval.
/// @param[out] right Controls on the later interval.
inline void split(const Controls& p, double u, Controls& left, Controls& right) noexcept {
    const auto ab = mix(p[0], p[1], u);
    const auto bc = mix(p[1], p[2], u);
    const auto cd = mix(p[2], p[3], u);
    const auto abc = mix(ab, bc, u);
    const auto bcd = mix(bc, cd, u);
    const auto middle = mix(abc, bcd, u);
    left = {p[0], ab, abc, middle};
    right = {middle, bcd, cd, p[3]};
}

/// @brief Propagate the original Cartesian uncertainty under constant random velocity.
/// @param initial Covariance at the original left knot.
/// @param t Seconds from this same knot, even for clipped merges.
/// @return Ballistic covariance. The mean follows its separate state interpolant.
inline rates::Gaussian ballistic(const rates::Gaussian& initial, double t) noexcept {
    auto result = initial;
    const auto& b = initial.velocity_position_m2ps;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const double c = initial.velocity_m2ps2[i][j];
            result.position_m2[i][j] =
                std::fma(t, std::fma(t, c, b[i][j] + b[j][i]), initial.position_m2[i][j]);
            result.velocity_position_m2ps[i][j] = std::fma(t, c, b[i][j]);
        }
    return result;
}

/// @brief Validate constant random velocity against the supplied far covariance.
/// @param left Source left knot.
/// @param right Source right knot.
/// @param h Source duration in seconds.
/// @return Whether the two descriptions close within the stated input consistency tolerance.
inline bool closes(const rates::Gaussian& left, const rates::Gaussian& right, double h) noexcept {
    const auto predicted = ballistic(left, h);
    constexpr double tolerance = 32. * std::numeric_limits<double>::epsilon();
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const double c = left.velocity_m2ps2[i][j];
            const double v = left.velocity_position_m2ps[i][j],
                         w = left.velocity_position_m2ps[j][i];
            const double position = std::abs(left.position_m2[i][j]) +
                                    h * (std::abs(v) + std::abs(w) + h * std::abs(c));
            const double velocity = std::abs(v) + h * std::abs(c);
            if (!std::isfinite(position) || !std::isfinite(velocity) ||
                c != right.velocity_m2ps2[i][j] ||
                !(std::abs(predicted.position_m2[i][j] - right.position_m2[i][j]) <=
                  tolerance * position) ||
                !(std::abs(predicted.velocity_position_m2ps[i][j] -
                           right.velocity_position_m2ps[i][j]) <= tolerance * velocity))
                return false;
        }
    return true;
}

/// @brief Evaluate the joint covariance at one time by de Casteljau interpolation.
/// @param p Validated covariance controls.
/// @param u Fraction of the source interval.
/// @return Joint covariance with an unused zero mean.
inline rates::Gaussian evaluate(const Controls& p, double u) noexcept {
    if (u == 0.) return p.front();
    if (u == 1.) return p.back();
    Controls left, right;
    split(p, u, left, right);
    return left.back();
}
} // namespace conjkit::ephemeris_pc::covariance
