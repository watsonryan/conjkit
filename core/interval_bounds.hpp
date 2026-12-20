/**
 * @file interval_bounds.hpp
 * @brief Closed binary64 intervals for outward bounds in ground and ephemeris studies.
 * @author Watson
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

/// @brief Internal arithmetic under round-to-nearest with gradual underflow.
namespace conjkit::interval {
/// @brief Closed interval enclosing a real scalar. Nonfinite bounds fail the proof.
struct Range {
    double lo; ///< Inclusive lower bound.
    double hi; ///< Inclusive upper bound.

    /// @brief Represent an exactly known binary64 input.
    /// @param x Exact input.
    constexpr Range(double x = 0.) : lo(x), hi(x) {}

    /// @brief Store outward bounds.
    /// @param l Lower endpoint.
    /// @param h Upper endpoint.
    constexpr Range(double l, double h) : lo(l), hi(h) {}

    /// @brief Test whether both endpoints equal the given scalar.
    /// @param x Value to compare.
    /// @return True for an exact singleton at x.
    bool is(double x) const noexcept { return lo == x && hi == x; }

    /// @brief Check arithmetic range.
    /// @return True if both bounds are finite and ordered.
    bool finite() const noexcept { return std::isfinite(lo) && std::isfinite(hi) && lo <= hi; }
};

/// @brief Expand a rounded elementary result by one neighbor on each side.
/// @param lo Rounded lower endpoint.
/// @param hi Rounded upper endpoint.
/// @return Outward enclosure including subnormal inputs under gradual underflow.
inline Range widen(double lo, double hi) noexcept {
    constexpr double inf = std::numeric_limits<double>::infinity();
    return {std::nextafter(lo, -inf), std::nextafter(hi, inf)};
}

/// @brief Outward addition, retaining exact identities and cancellation.
/// @param a Left operand.
/// @param b Right operand.
/// @return Sum enclosure.
inline Range operator+(Range a, Range b) noexcept {
    if (!a.finite() || !b.finite()) return {1., -1.};
    if (a.is(0.)) return b;
    if (b.is(0.)) return a;
    if (a.lo == a.hi && b.is(-a.lo) && a.finite()) return {};
    return widen(a.lo + b.lo, a.hi + b.hi);
}

/// @brief Outward subtraction.
/// @param a Minuend.
/// @param b Subtrahend.
/// @return Difference enclosure.
inline Range operator-(Range a, Range b) noexcept {
    return a + Range{-b.hi, -b.lo};
}

/// @brief Product via all four extreme values.
/// @param a Left operand.
/// @param b Right operand.
/// @return Product enclosure.
inline Range operator*(Range a, Range b) noexcept {
    if (!a.finite() || !b.finite()) return {1., -1.};
    if (a.is(0.) || b.is(0.)) return {};
    if (a.is(1.)) return b;
    if (b.is(1.)) return a;
    const auto [lo, hi] = std::minmax({a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi});
    return widen(lo, hi);
}

/// @brief Division by a proven positive interval.
/// @param a Numerator.
/// @param b Positive denominator.
/// @return Quotient enclosure, or reversed endpoints on arithmetic failure.
inline Range operator/(Range a, Range b) noexcept {
    if (!a.finite() || !b.finite() || !(b.lo > 0.)) return {1., -1.};
    if (b.is(1.) || a.is(0.)) return a;
    return a * widen(1. / b.hi, 1. / b.lo);
}
} // namespace conjkit::interval
