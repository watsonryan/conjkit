/**
 * @file ephemeris_orbit_bounds.hpp
 * @brief Check proposed time exclusions against both five-point position interpolants.
 * @author Watson
 */
#pragma once
#include "ephemeris_orbit.hpp"
#include "core/numerics/interval_bounds.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numeric>

namespace conjkit::ephemeris_pc::orbit {
/// @brief Enclosures for the three Cartesian position coordinates in meters.
using Box = std::array<interval::Range, 3>;

/// @brief Enclose the tangent and all four residuals of the Hermite position in Anchor::at.
/// @param a Original five-point support in local seconds.
/// @param t Closed span within the bracketing interval.
/// @return Outward component ranges, or a nonfinite or reversed interval on arithmetic failure.
inline Box bounds(const Anchor& a, interval::Range t) noexcept {
    using interval::Range;
    const auto& ref = a.samples[2].state;
    Box residual{};
    for (unsigned k = 0; k < 5; ++k) {
        if (k == 2) continue;
        Range w{1.}, slope{};
        for (unsigned j = 0; j < 5; ++j) {
            if (j == k) continue;
            // The range division operator requires a strictly positive divisor.
            const double sign = k > j ? 1. : -1.;
            const Range spacing = sign * (Range{a.times[k]} - a.times[j]);
            w = w * (sign * (t - a.times[j]) / spacing);
            slope = slope + sign / spacing;
        }
        const Range u = t - a.times[k];
        const Range square = w * w;
        const Range position = square * (1. - 2. * slope * u);
        const Range derivative = square * u;
        const auto& s = a.samples[k].state;
        for (unsigned j = 0; j < 3; ++j) {
            const auto dr = Range{s.position_m[j]} - ref.position_m[j] +
                            (Range{a.times[2]} - a.times[k]) * ref.velocity_mps[j];
            const auto dv = Range{s.velocity_mps[j]} - ref.velocity_mps[j];
            residual[j] = position * dr + (derivative * dv + residual[j]);
        }
    }
    for (unsigned j = 0; j < 3; ++j)
        residual[j] = ref.position_m[j] + ((t - a.times[2]) * ref.velocity_mps[j] + residual[j]);
    return residual;
}

/// @brief Spatial exclusion proposed by the endpoint or local Gaussian screen.
struct Exclusion {
    Vec3 normal{};      ///< Projection direction. The coarse check uses radial distance instead.
    double threshold{}; ///< Projected radius plus the same uncertainty padding as the time screen.
    Vec3 along{};       ///< Additional velocity projection for a transverse exclusion.
    double along_threshold{}; ///< Padded support along the velocity projection.
};

/// @brief Check the convex blends on a proposed exclusion, subdividing inconclusive boxes.
/// @param pair Original stencils and collision radius.
/// @param guard Proposed spatial exclusion with its uncertainty margin.
/// @param t Local time range in seconds.
/// @param[in,out] remaining Maximum number of additional splits for the whole exclusion.
/// @param depth Recursion budget.
/// @return True only when nominal positions remain separated across the entire time range.
inline bool separated(const Pair& pair, const Exclusion& guard, interval::Range t,
                      unsigned& remaining, unsigned depth) noexcept {
    const std::array boxes{bounds(pair.first, t), bounds(pair.second, t), bounds(pair.third, t),
                           bounds(pair.fourth, t)};
    for (const auto& box : boxes)
        for (auto x : box)
            if (!x.finite()) return false;
    const bool coarse = guard.normal == Vec3{};
    interval::Range projection, along, distance2;
    for (unsigned j = 0; j < 3; ++j) {
        const auto blend = [j](const Box& a, const Box& b) {
            return interval::Range{std::min(a[j].lo, b[j].lo), std::max(a[j].hi, b[j].hi)};
        };
        const auto delta = blend(boxes[2], boxes[3]) - blend(boxes[0], boxes[1]);
        if (!delta.finite()) return false;
        if (coarse) {
            const interval::Range gap{std::max({delta.lo, -delta.hi, 0.})};
            distance2 = distance2 + gap * gap;
        } else {
            projection = projection + guard.normal[j] * delta;
            along = along + guard.along[j] * delta;
        }
    }
    if (coarse) {
        const auto radius2 = interval::Range{guard.threshold} * guard.threshold;
        if (distance2.finite() && radius2.finite() && distance2.lo > radius2.hi) return true;
    } else {
        // Each projection alone separates the whole box from the padded ellipsoid.
        const auto outside = [](interval::Range x, double threshold) {
            return threshold > 0. && x.finite() && (x.lo > threshold || x.hi < -threshold);
        };
        if (outside(projection, guard.threshold) || outside(along, guard.along_threshold))
            return true;
    }
    const auto m = std::midpoint(t.lo, t.hi);
    if (!remaining || !depth || m == t.lo || m == t.hi) return false;
    --remaining;
    return separated(pair, guard, {t.lo, m}, remaining, depth - 1) &&
           separated(pair, guard, {m, t.hi}, remaining, depth - 1);
}

/// @brief Veto a time exclusion if nominal contact cannot be ruled out. No Gaussian tail bound.
/// @param pair Prepared orbital pair.
/// @param guard Spatial cutoff proposed for this omission.
/// @param begin First omitted local instant in seconds.
/// @param end Last omitted local instant in seconds.
/// @return Whether the proposed omission leaves every possible nominal contact in the mesh.
inline bool can_omit(const Pair& pair, const Exclusion& guard, double begin, double end) noexcept {
    if (begin == end) return true;
    volatile double tiny = std::numeric_limits<double>::denorm_min();
    if (!(guard.threshold > 0.) || !std::isfinite(guard.threshold) || !(begin < end) ||
        !std::numeric_limits<double>::is_iec559 || std::fegetround() != FE_TONEAREST ||
        !(tiny + tiny > tiny))
        return false;
    unsigned remaining = 256;
    return separated(pair, guard, {begin, end}, remaining, 24);
}
} // namespace conjkit::ephemeris_pc::orbit
