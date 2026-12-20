/**
 * @file closest.hpp
 * @brief Estimate minimum center distance on a closed pair of nominal interpolants.
 * @author Watson
 */
#pragma once
#include "pair_geometry.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <expected>
#include <numeric>
#include <optional>
#include <string_view>

namespace conjkit::pair_screen::detail {
/// @brief One nominal minimum. The epoch is rounded only for display.
struct Closest {
    Instant tca{};                     ///< Nearest integer nanosecond.
    double miss_m{};                   ///< Norm of secondary minus primary position in meters.
    double speed_mps{};                ///< Relative speed along the interpolants.
    Vec3 position{};                   ///< Relative displacement in the input axes, in meters.
    Vec3 velocity{};                   ///< Relative velocity in meters per second.
    std::optional<Vec3> rtn_m;         ///< Relative position in the primary RTN frame, if defined.
    encounter::detail::Wide squared{}; ///< Retain low bits when comparing nearly equal ranges.
};

namespace closest_detail {
using encounter::detail::inner;
using encounter::detail::Row;
using encounter::detail::Wide;

/// @brief Relative Bernstein positions and their physical velocities on the same domain.
struct Curve {
    std::array<Row<3>, 4> x; ///< Cubic in meters.
    std::array<Row<3>, 3> v; ///< Quadratic in meters per second.
};

/// @brief Restrict a Bernstein polynomial to each half with de Casteljau subdivision.
/// @param controls Original vector ordinates.
/// @param[out] left Ordinates on the first half of the span.
/// @param[out] right Ordinates on the second half of the span.
template <std::size_t N>
void split(std::array<Row<3>, N> controls, std::array<Row<3>, N>& left,
           std::array<Row<3>, N>& right) {
    for (std::size_t n = N; n > 0; --n) {
        left[N - n] = controls.front();
        right[n - 1] = controls[n - 1];
        for (std::size_t i = 1; i < n; ++i)
            for (unsigned k = 0; k < 3; ++k)
                controls[i - 1][k] = (controls[i - 1][k] + controls[i][k]) * .5;
    }
}

/// @brief Bernstein coefficients of 10 x·v, proportional to the derivative of squared range.
/// @param curve Relative cubic and velocity controls with optional positive scale factors.
/// @return Quintic coefficients, ordered from the left endpoint to the right.
inline Row<6> range_slope(const Curve& curve) {
    // These are the Bernstein coefficients of 10 x·v, using the product rule
    // B_i^3 B_j^2 = C(3,i) C(2,j) B_{i+j}^5 / C(5,i+j). A single sign
    // excludes interior extrema. Constant displacement needs only the endpoints.
    const auto d = [&](unsigned i, unsigned j) { return inner(curve.x[i], curve.v[j]); };
    return {10. * d(0, 0),
            6. * d(1, 0) + 4. * d(0, 1),
            3. * d(2, 0) + 6. * d(1, 1) + d(0, 2),
            d(3, 0) + 6. * d(2, 1) + 3. * d(1, 2),
            4. * d(3, 1) + 6. * d(2, 2),
            10. * d(3, 2)};
}

/// @brief Test every possible stationary point, including multiple extrema in one cubic.
/// @param curve Restricted relative position and velocity.
/// @param a Lower time offset in nanoseconds.
/// @param b Upper time offset in nanoseconds.
/// @param[in,out] budget Remaining subdivisions on this source interval.
/// @param consider Evaluate a candidate offset on the original stencils.
/// @return False if a numerical or work limit prevents completion.
template <class Candidate>
bool stationary(const Curve& curve, double a, double b, unsigned& budget,
                const Candidate& consider) {
    const auto slope = range_slope(curve);
    bool negative{}, positive{};
    for (auto s : slope) {
        if (!std::isfinite(s.hi)) return false;
        negative |= s.hi < 0.;
        positive |= s.hi > 0.;
    }
    if (!negative || !positive) return true;
    if (!budget) return false;
    --budget;
    const double mid = std::midpoint(a, b);
    if (mid == a || mid == b || b - a < 1.e-9) return consider(mid);

    // Subdivide position and velocity separately to preserve a high-order
    // zero of range rate when the relative position also vanishes.
    Curve left, right;
    split(curve.x, left.x, right.x);
    split(curve.v, left.v, right.v);
    if (inner(left.x.back(), left.v.back()).hi == 0. && !consider(mid)) return false;
    return stationary(left, a, mid, budget, consider) &&
           stationary(right, mid, b, budget, consider);
}
} // namespace closest_detail

/// @brief Search one available interval, retaining both one-sided endpoint candidates.
/// @param first Primary original interpolation support.
/// @param second Secondary original interpolation support.
/// @param begin First epoch in the clipped interval.
/// @param end Final epoch in the clipped interval.
/// @return Best nominal estimate or an explicit reason to flag this interval as incomplete.
inline std::expected<Closest, std::string_view>
closest(const trajectory::Arc& first, const trajectory::Arc& second, Instant begin, Instant end) {
    using namespace closest_detail;
    const auto ns = static_cast<double>(elapsed(begin, end));
    const auto seconds = Wide{ns} / 1.e9;
    Curve curve;
    std::optional<Closest> best;
    const auto consider = [&](double offset) {
        const auto a = sample(first, begin, offset), b = sample(second, begin, offset);
        Row<3> x, v;
        Closest point;
        for (unsigned k = 0; k < 3; ++k) {
            x[k] = b.position[k] - a.position[k];
            v[k] = b.velocity[k] - a.velocity[k];
            point.position[k] = x[k].hi;
            point.velocity[k] = v[k].hi;
        }
        if (offset == 0. || offset == ns) {
            curve.x[offset == 0. ? 0 : 3] = x;
            curve.v[offset == 0. ? 0 : 2] = v;
        }
        point.tca = {begin.tai_ns + std::llround(offset)};
        point.miss_m = std::hypot(x[0].hi, x[1].hi, x[2].hi);
        point.speed_mps = std::hypot(v[0].hi, v[1].hi, v[2].hi);
        point.squared = inner(x, x);
        if (!std::isfinite(point.miss_m) || !std::isfinite(point.speed_mps) ||
            !std::isfinite(point.squared.hi) ||
            (point.miss_m != 0. && !std::isnormal(point.squared.hi)))
            return false;
        const double difference = best ? (point.squared - best->squared).hi : -1.;
        if (difference < 0. || (difference == 0. && point.tca < best->tca)) {
            point.rtn_m = rtn(a, point.position);
            best = point;
        }
        return true;
    };
    if (!consider(0.) || !consider(ns)) return std::unexpected("arithmetic_range");
    for (unsigned k = 0; k < 3; ++k) {
        curve.x[1][k] = curve.x[0][k] + seconds * curve.v[0][k] / 3.;
        curve.x[2][k] = curve.x[3][k] - seconds * curve.v[2][k] / 3.;
        curve.v[1][k] = 3. * (curve.x[2][k] - curve.x[1][k]) / seconds;
    }
    unsigned budget = 4096;
    if (!stationary(curve, 0., ns, budget, consider))
        return std::unexpected(budget ? "arithmetic_range" : "work_limit");
    return *best;
}
} // namespace conjkit::pair_screen::detail
