/**
 * @file ephemeris_positivity.hpp
 * @brief Outward interval tests for the full joint covariance along one original source step.
 * @author Watson
 */
#pragma once

#include "ephemeris_covariance.hpp"
#include "core/numerics/interval_bounds.hpp"
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace conjkit::ephemeris_pc::covariance {
/// @brief Outcome of a sufficient, bounded positivity proof.
enum class Check {
    valid,     ///< All control hulls were certified.
    invalid,   ///< An actual endpoint or midpoint violates the covariance contract.
    unresolved ///< Floating-point bounds or work limits preclude a proof.
};

using interval::Range;
using interval::widen;

/// @brief Symmetric joint matrix stored in lower triangular order.
using Matrix = std::array<Range, 21>;
/// @brief Cubic control hull for the position, velocity and cross blocks.
using Hull = std::array<Matrix, 4>;

/// @brief Pack one matrix coordinate, with i at least j.
/// @param i Row index.
/// @param j Column index.
/// @return Lower triangular offset.
constexpr unsigned index(unsigned i, unsigned j) noexcept {
    return i * (i + 1) / 2 + j;
}

/// @brief Interval LDLᵀ elimination on a symmetric control matrix, without an inverse.
/// @param a Enclosed lower triangle of the full six-dimensional covariance.
/// @return Strictly positive position pivots followed by nonnegative conditional velocity pivots.
inline Check positive(Matrix a) noexcept {
    for (auto x : a)
        if (!x.finite()) return Check::unresolved;
    for (unsigned k = 0; k < 6; ++k) {
        const auto pivot = a[index(k, k)];
        if (!pivot.finite()) return Check::unresolved;
        if (pivot.hi < 0. || (k < 3 && pivot.hi == 0.)) return Check::invalid;
        if (pivot.lo <= 0.) {
            if (k < 3 || !pivot.is(0.)) return Check::unresolved;
            for (unsigned i = k + 1; i < 6; ++i)
                if (!a[index(i, k)].is(0.)) return Check::unresolved;
            continue;
        }
        for (unsigned i = k + 1; i < 6; ++i) {
            const auto scale = a[index(i, k)] / pivot;
            if (!scale.finite()) return Check::unresolved;
            for (unsigned j = k + 1; j <= i; ++j) {
                auto& entry = a[index(i, j)];
                const auto product = scale * a[index(j, k)];
                if (!product.finite()) return Check::unresolved;
                entry = entry - product;
                if (!entry.finite()) return Check::unresolved;
            }
        }
    }
    return Check::valid;
}

/// @brief Include an actual stored coefficient as well as the ideal algebraic coefficient.
/// @param interval Computed interval bound.
/// @param stored Rounded coefficient used to evaluate the polynomial.
/// @return Hull of both, propagating failures.
inline Range include(Range interval, double stored) noexcept {
    if (!interval.finite() || !std::isfinite(stored)) return {1., -1.};
    return {std::min(interval.lo, stored), std::max(interval.hi, stored)};
}

/// @brief Enclose the chosen polynomial on the original (unclipped) axis.
/// @param p Actual numerical controls with original endpoint matrices.
/// @param duration_ns Exact positive duration in integer nanoseconds, at most 2^53.
/// @param ballistic Bound direct propagation from the source knot instead of Hermite interpolation.
/// @return Enclosed polynomial controls on normalized time.
inline Hull bounds(const Controls& p, std::uint64_t duration_ns, bool ballistic) noexcept {
    Hull out{};
    const auto h = include(Range(static_cast<double>(duration_ns)) / 1.e9,
                           static_cast<double>(duration_ns) * 1.e-9);
    for (unsigned i = 0; i < 3; ++i) {
        for (unsigned j = 0; j < 3; ++j) {
            const Range a = p.front().position_m2[i][j], b = p.back().position_m2[i][j];
            const Range v = p.front().velocity_position_m2ps[i][j],
                        w = p.back().velocity_position_m2ps[i][j];
            const Range d = v + p.front().velocity_position_m2ps[j][i];
            const Range c = p.front().velocity_m2ps2[i][j];
            const auto cross = index(i + 3, j);
            if (ballistic) {
                // Elevate the ballistic quadratic and linear blocks exactly in real arithmetic.
                // Endpoint checks never substitute the supplied far knot into this trajectory.
                for (unsigned k = 0; k < 4; ++k)
                    out[k][cross] = v + (h * k / 3.) * c;
                if (j > i) continue;
                const auto position = index(i, j);
                for (auto& matrix : out)
                    matrix[index(i + 3, j + 3)] = c;
                out[0][position] = a;
                out[1][position] = a + (h / 3.) * d;
                out[2][position] = a + (h / 3.) * (2. * d + h * c);
                out[3][position] = a + h * (d + h * c);
                continue;
            }
            const Range e = w + p.back().velocity_position_m2ps[j][i];
            const auto correction = (b - a) / h - (d + e) * .5;
            out[0][cross] = v;
            out[3][cross] = w;
            out[1][cross] =
                include((v * 2. + w) / 3. + correction, p[1].velocity_position_m2ps[i][j]);
            out[2][cross] =
                include((v + w * 2.) / 3. + correction, p[2].velocity_position_m2ps[i][j]);
            if (j > i) continue;
            const auto position = index(i, j), velocity = index(i + 3, j + 3);
            out[0][position] = a;
            out[3][position] = b;
            out[1][position] = include(a + (h / 3.) * d, p[1].position_m2[i][j]);
            out[2][position] = include(b - (h / 3.) * e, p[2].position_m2[i][j]);
            const Range f = p.back().velocity_m2ps2[i][j];
            out[0][velocity] = c;
            out[3][velocity] = f;
            out[1][velocity] = include((c * 2. + f) / 3., p[1].velocity_m2ps2[i][j]);
            out[2][velocity] = include((c + f * 2.) / 3., p[2].velocity_m2ps2[i][j]);
        }
    }
    return out;
}

/// @brief Prove the convex hull or split at its midpoint, preserving outward rounding.
/// @param p Enclosed controls with both outer endpoints already verified.
/// @param[in,out] budget Remaining bisections shared across all child intervals.
/// @param depth Remaining stack allowance.
/// @return Whole-step result. A failed control alone never demonstrates an invalid trajectory.
inline Check interior_bounds(const Hull& p, std::size_t& budget, unsigned depth) noexcept {
    if (positive(p[1]) == Check::valid && positive(p[2]) == Check::valid) return Check::valid;
    if (!budget || !depth) return Check::unresolved;
    --budget;
    Hull left{}, right{};
    left[0] = p[0];
    right[3] = p[3];
    for (unsigned i = 0; i < p[0].size(); ++i) {
        const auto a = (p[0][i] + p[1][i]) * .5, b = (p[1][i] + p[2][i]) * .5,
                   c = (p[2][i] + p[3][i]) * .5;
        left[1][i] = a;
        right[2][i] = c;
        left[2][i] = (a + b) * .5;
        right[1][i] = (b + c) * .5;
        left[3][i] = right[0][i] = (left[2][i] + right[1][i]) * .5;
    }
    const auto midpoint = positive(left[3]);
    if (midpoint != Check::valid) return midpoint;
    const auto l = interior_bounds(left, budget, depth - 1);
    if (l == Check::invalid) return l;
    const auto r = interior_bounds(right, budget, depth - 1);
    return r == Check::valid ? l : r;
}

/// @brief Whole original-step enclosure under IEC 60559 binary64 and gradual underflow.
/// @param p Rounded polynomial to evaluate.
/// @param duration_ns Exact duration enclosing the underlying SI conversion.
/// @param budget Total allowed bisections for this bracket.
/// @param ballistic Whether to enclose direct ballistic propagation.
/// @return Validity or a distinct numerical or physical failure.
inline Check certify(const Controls& p, std::uint64_t duration_ns, std::size_t budget,
                     bool ballistic) noexcept {
    volatile double tiny = std::numeric_limits<double>::denorm_min();
    if (!std::numeric_limits<double>::is_iec559 || std::fegetround() != FE_TONEAREST ||
        !(tiny + tiny > tiny))
        return Check::unresolved;
    const auto hull = bounds(p, duration_ns, ballistic);
    for (const auto& matrix : hull)
        for (auto value : matrix)
            if (!value.finite()) return Check::unresolved;
    for (unsigned i : {0u, 3u}) {
        const auto result = positive(hull[i]);
        if (result != Check::valid) return result;
    }
    return interior_bounds(hull, budget, 32);
}
} // namespace conjkit::ephemeris_pc::covariance
