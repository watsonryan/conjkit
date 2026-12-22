/**
 * @file ephemeris_search.hpp
 * @brief Select the covariance interpolation used in the orbital time search.
 * @author Watson
 */
#pragma once

#include "ephemeris_orbit.hpp"
#include <conjkit/errors.hpp>
#include <algorithm>
#include <cmath>
#include <limits>

namespace conjkit::ephemeris_pc::orbit {
/// @brief Evaluate one search stencil, keeping its choice separate from the rate model.
/// @param stencil Five consecutive original samples.
/// @param left Earlier covariance epoch.
/// @param right Later covariance epoch.
/// @param t Seconds from the start of the merged interval.
/// @param mu Gravitational parameter in SI.
/// @param[in,out] counts Interpolation decisions made during this search.
/// @return Search covariance at the interpolated mean, or unavailable source support.
inline std::expected<Estimate, rates::Error> search_stencil(const Anchor& stencil, Anchor left,
                                                            Anchor right, double t, double mu,
                                                            Search& counts) noexcept {
    const auto rows = stencil.samples;
    const auto& times = stencil.times;
    if (!rows.front().velocity) return std::unexpected(rates::Error::invalid_input);
    // StateCovInterp tests the sum of the first velocity block, including cross terms.
    double sum = 0.;
    for (const auto& row : rows.front().velocity->marginal_m2ps2)
        sum += (row[0] + row[1]) + row[2];
    if (sum != 0.) {
        ++counts.transported;
        left.samples = right.samples = rows;
        left.times = right.times = times;
        const auto result = estimates(left, right, t, mu);
        if (!result) return error_of(result);
        return (*result)[2];
    }
    ++counts.lagrange;
    Estimate result{};
    result.state = stencil.mean(t);
    for (const auto& row : rows)
        if (!row.velocity || !row.position_m2 || !trajectory::valid_covariance(source_matrix(row)))
            return std::unexpected(rates::Error::covariance);
    // Evaluate differences from the center sample to preserve constant covariance exactly.
    const auto center = source_matrix(rows[2]);
    result.covariance = center;
    for (int i = 0; i < 5; ++i) {
        if (i == 2) continue;
        double w = 1.;
        for (int j = 0; j < 5; ++j)
            if (i != j) w *= (t - times[j]) / (times[i] - times[j]);
        const auto p = source_matrix(rows[i]);
        for (int j = 0; j < 6; ++j)
            for (int k = 0; k <= j; ++k)
                result.covariance[j][k] = result.covariance[k][j] =
                    std::fma(w, p[j][k] - center[j][k], result.covariance[j][k]);
    }
    return result;
}

/// @brief Return an exact knot or blend the two distinct adjacent search stencils.
/// @param left Earlier epoch.
/// @param right Later epoch.
/// @param t Local time in seconds.
/// @param mu Gravitational parameter in SI.
/// @param[in,out] counts Search interpolation statistics.
/// @return Cartesian mean and covariance for the time search.
inline std::expected<Estimate, rates::Error> search_estimate(const Anchor& left,
                                                             const Anchor& right, double t,
                                                             double mu, Search& counts) noexcept {
    // The reference epoch threshold is expressed in days.
    constexpr double match_s = 86400. * 100. * std::numeric_limits<double>::epsilon();
    const auto& near = t - left.epoch <= right.epoch - t ? left : right;
    if (std::abs(near.epoch - t) < match_s) {
        ++counts.exact;
        const auto k = std::ranges::find(near.times, near.epoch) - near.times.begin();
        return Estimate{near.samples[k].state, near.covariance};
    }
    auto a = search_stencil(left, left, right, t, mu, counts);
    if (!a || left.samples.data() == right.samples.data()) return a;
    const auto b = search_stencil(right, left, right, t, mu, counts);
    if (!b) return error_of(b);
    const double f = (t - left.epoch) / (right.epoch - left.epoch);
    for (int i = 0; i < 3; ++i) {
        auto& x = a->state.position_m[i];
        auto& v = a->state.velocity_mps[i];
        x = std::lerp(x, b->state.position_m[i], f);
        v = std::lerp(v, b->state.velocity_mps[i], f);
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            a->covariance[i][j] = std::lerp(a->covariance[i][j], b->covariance[i][j], f);
    return *a;
}

/// @brief Form the independent relative position metric used only for search.
/// @param pair Source brackets for the two objects.
/// @param t Geometric seed in local seconds.
/// @param[in,out] cell Search diagnostics and position eigenvalue changes.
/// @return Conditioned position covariance and nominal relative motion.
inline std::expected<rates::Flow, rates::Error> search_flow(const Pair& pair, double t,
                                                            Segment& cell) noexcept {
    const double mu = pair.options.mu_m3_s2;
    const auto a = search_estimate(pair.first, pair.second, t, mu, cell.search);
    const auto b = search_estimate(pair.third, pair.fourth, t, mu, cell.search);
    if (!a || !b) return std::unexpected(!a ? a.error() : b.error());
    rates::Gaussian state{};
    for (int i = 0; i < 3; ++i) {
        state.mean.position_m[i] = a->state.position_m[i] - b->state.position_m[i];
        state.mean.velocity_mps[i] = a->state.velocity_mps[i] - b->state.velocity_mps[i];
        for (int j = 0; j < 3; ++j)
            state.position_m2[i][j] = a->covariance[i][j] + b->covariance[i][j];
    }
    return rates::condition_orbital(state, HardBodyRadius{pair.radius}, pair.options.conditioning,
                                    cell.remediation);
}
} // namespace conjkit::ephemeris_pc::orbit
