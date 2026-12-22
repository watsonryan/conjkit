/**
 * @file transition.cpp
 * @brief Check individual one-sided distributions through fixed-time Cartesian jumps.
 * @author Watson
 */
#include "transition_checks.hpp"
#include "core/numerics/interval_bounds.hpp"
#include <bit>
#include <algorithm>
#include <cmath>
#include <limits>

namespace conjkit::trajectory {
namespace {
/// @brief Exact sum of the products in one 9-by-9 covariance contraction or a three-axis norm.
/// @details Binary64 values are integers times 2^-1074. We sum triple products in units of
/// 2^-3222. Each factor needs fewer than 2098 bits plus a sign or exactly 2098 bits at
/// maximum magnitude. Even 82 maximal products fit below bit 6301. An 11-bit radix gives
/// five digits per significand. Before carrying, at most 82*125 signed terms below 2^43
/// can contribute to a bin, which keeps the signed integer calculation within range.
class ExactSum {
    static constexpr int bits = 11;                       ///< Radix exponent.
    static constexpr std::int64_t mask = (1 << bits) - 1; ///< Low digit.
    static constexpr int unit = -3 * 1074;                ///< Binary exponent of the first bin.
    std::array<std::int64_t, 576>
        bins{}; ///< Little-endian signed digits with spare sign extension.

    /// @brief Binary significand shifted relative to the smallest positive subnormal.
    struct Factor {
        std::uint64_t mantissa; ///< Unsigned integer before the shift.
        int shift;              ///< Exact shift from units of 2^-1074.
        /// @brief Split a finite value, keeping its sign external to the digit products.
        /// @param x Finite binary64 value.
        explicit Factor(double x) noexcept {
            const auto word = std::bit_cast<std::uint64_t>(x);
            constexpr std::uint64_t leading = std::uint64_t{1} << 52;
            const int exponent = (word >> 52) & 0x7ff;
            mantissa = (word & (leading - 1)) | (exponent ? leading : 0);
            shift = exponent ? exponent - 1 : 0;
        }
        /// @brief Extract one radix digit.
        /// @param index Digit index counted from the right.
        /// @return Nonnegative integer below the radix.
        std::int64_t digit(int index) const noexcept { return (mantissa >> (bits * index)) & mask; }
    };
    /// @brief Carry toward the sign digit using the C++23 arithmetic right shift.
    void normalize() noexcept {
        for (std::size_t i = 0; i + 1 < bins.size(); ++i) {
            bins[i + 1] += bins[i] >> bits;
            bins[i] &= mask;
        }
    }

  public:
    /// @brief Accumulate a finite product before any multiplication, cancellation or underflow.
    /// @param a First binary64 factor.
    /// @param b Second factor, one for a scalar.
    /// @param c Third factor, one for an ordinary product.
    void add(double a, double b = 1., double c = 1.) noexcept {
        if (a == 0. || b == 0. || c == 0.) return;
        const Factor x{a}, y{b}, z{c};
        const int shift = x.shift + y.shift + z.shift;
        const auto sign = (std::signbit(a) ^ std::signbit(b) ^ std::signbit(c)) ? -1 : 1;
        const std::int64_t scale = sign * (1 << (shift % bits));
        for (int i = 0; i < 5; ++i) {
            if (!x.digit(i)) continue;
            for (int j = 0; j < 5; ++j) {
                if (!y.digit(j)) continue;
                const auto factor = scale * x.digit(i) * y.digit(j);
                for (int k = 0; k < 5; ++k)
                    bins[shift / bits + i + j + k] += factor * z.digit(k);
            }
        }
    }

    /// @brief Test the exact sign after all cancellations.
    /// @return True precisely for a strictly positive sum.
    bool positive() noexcept {
        normalize();
        return bins.back() >= 0 && std::ranges::any_of(bins, [](auto x) { return x != 0; });
    }

    /// @brief Round the absolute sum upward, preserving subnormal and overflow decisions.
    /// @return Smallest binary64 value no smaller than the exact magnitude.
    double magnitude() noexcept {
        normalize();
        if (bins.back() < 0) {
            for (auto& entry : bins)
                entry = -entry;
            normalize();
        }
        int hi = static_cast<int>(bins.size()) - 1;
        while (hi && !bins[hi])
            --hi;
        if (!bins[hi]) return 0.;
        const int top =
            hi * bits + static_cast<int>(std::bit_width(static_cast<std::uint64_t>(bins[hi]))) - 1;
        const int cut = std::max(-1074 - unit, top - 52);
        const int lo = cut / bits;
        std::uint64_t value = 0;
        for (int i = hi; i >= lo; --i)
            value = (value << bits) | static_cast<std::uint64_t>(bins[i]);
        const int lost = cut % bits;
        const bool remainder =
            (value & ((1u << lost) - 1)) ||
            std::any_of(bins.begin(), bins.begin() + lo, [](auto x) { return x != 0; });
        return std::ldexp(static_cast<double>((value >> lost) + remainder), cut + unit);
    }
};

/// @brief Compare a covariance square with the product of two individual variances.
/// @param covariance Symmetric off-diagonal element.
/// @param a First marginal variance.
/// @param b Second marginal variance.
/// @return True exactly when the corresponding two-dimensional principal minor is nonnegative.
bool feasible(double covariance, double a, double b) noexcept {
    ExactSum minor;
    minor.add(covariance, covariance);
    minor.add(-a, b);
    return !minor.positive();
}

/// @brief Signed exact bordered minor of at most nine binary64 rows.
/// @details Each row contributes one factor in units of 2^-1074. The magnitude at
/// order n is below n! times 2^(2098n), so 18901 bits suffice at order nine.
/// A shifted significand uses at most four radix digits. At most 9*4 terms,
/// each below 2^52, contribute to one signed digit before carrying. Only the
/// active digit span is stored. Recursive expansion has depth at most nine.
class Minor {
    static constexpr int width = 26;                    ///< Binary exponent of the digit radix.
    static constexpr std::int64_t radix = 1LL << width; ///< Unsigned digit limit.
    std::array<std::int64_t, 732> digits; ///< Signed base-2^26 coefficients, low order first.
    int first = 0;                        ///< First live digit.
    int end = 0; ///< Exclusive upper digit index. Zero for the null integer.

  public:
    /// @brief Initialize a zero accumulator, or one for the empty determinant.
    /// @param unit Select the determinant of the empty matrix.
    explicit Minor(bool unit = false) noexcept {
        if (unit) digits[end++] = 1;
    }

    /// @brief Accumulate one cofactor product without rounding the binary64 input.
    /// @param x Signed finite multiplication factor.
    /// @param other Exact minor of the preceding order.
    void add(double x, const Minor& other) noexcept {
        if (!other.end || x == 0.) return;
        const auto word = std::bit_cast<std::uint64_t>(x);
        const int exponent = (word >> 52) & 2047;
        constexpr auto leading = std::uint64_t{1} << 52;
        auto bits = (word & (leading - 1)) | (exponent ? leading : 0);
        const int shift = exponent ? exponent - 1 : 0;
        int offset = shift / width;
        int displacement = shift % width;
        while (bits) {
            auto digit = static_cast<std::int64_t>((bits << displacement) & (radix - 1));
            bits >>= width - displacement;
            displacement = 0;
            if (digit) {
                if (std::signbit(x)) digit = -digit;
                if (!end) first = end = offset + other.first;
                while (first > offset + other.first)
                    digits[--first] = 0;
                while (end < offset + other.end)
                    digits[end++] = 0;
                for (int i = other.first; i < other.end; ++i)
                    digits[offset + i] += digit * other.digits[i];
            }
            ++offset;
        }
    }

    /// @brief Bound each signed digit strictly below the radix, making the high digit decisive.
    void carry() noexcept {
        std::int64_t extra = 0;
        for (int i = first; i < end; ++i) {
            const auto x = digits[i] + extra;
            digits[i] = x % radix;
            extra = x / radix;
        }
        while (extra) {
            digits[end++] = extra % radix;
            extra /= radix;
        }
        while (end > first && digits[end - 1] == 0)
            --end;
        while (first < end && digits[first] == 0)
            ++first;
        if (first == end) first = end = 0;
    }

    /// @return Exact sign after carrying.
    int sign() const noexcept { return end == 0 ? 0 : digits[end - 1] < 0 ? -1 : 1; }
};

/// @brief Expand the leading selected row against exact signed cofactors.
/// @tparam N Size of the original symmetric matrix.
/// @param p Symmetric matrix in the original units.
/// @param rows Bit mask of remaining rows.
/// @param columns Bit mask of remaining columns.
/// @param[out] out Fresh exact integer for this minor.
template <std::size_t N>
void determinant(const std::array<std::array<double, N>, N>& p, unsigned rows, unsigned columns,
                 Minor& out) noexcept {
    const auto i = std::countr_zero(rows);
    const auto tail = rows & (rows - 1);
    bool negative = false;
    for (auto left = columns; left; left &= left - 1) {
        const auto j = std::countr_zero(left);
        const auto coefficient = negative ? -p[i][j] : p[i][j];
        negative = !negative;
        if (coefficient == 0.) continue;
        Minor child(!tail);
        if (tail) determinant(p, tail, columns ^ (1u << j), child);
        out.add(coefficient, child);
    }
    out.carry();
}

/// @brief Check exact Schur pivots through bordered determinants, including singular inputs.
/// @tparam N Number of components.
/// @param p Symmetric matrix, previously checked for finite entries.
/// @return True precisely for a positive semidefinite matrix.
template <std::size_t N>
bool exact_positive(const std::array<std::array<double, N>, N>& p) noexcept {
    static_assert(N <= 9);
    unsigned basis = 0;
    for (unsigned i = 0; i < N; ++i) {
        if (p[i][i] == 0.) continue; // Pairwise tests already require this entire row to vanish.
        const auto rows = basis | (1u << i);
        Minor diag;
        determinant(p, rows, rows, diag);
        if (diag.sign() < 0) return false;
        if (diag.sign() > 0) {
            basis = rows;
            continue;
        }
        // At zero residual variance every remaining cross covariance must vanish.
        // The denominator is the strictly positive determinant of the basis.
        for (unsigned j = i + 1; j < N; ++j) {
            if (p[j][j] == 0.) continue;
            Minor cross;
            determinant(p, rows, basis | (1u << j), cross);
            if (cross.sign()) return false;
        }
    }
    return true;
}

/// @brief Prove nonnegative Schur pivots with intervals, resolving doubtful signs exactly.
/// @tparam N Number of components, at most nine.
/// @param p Input covariance in the declared SI frame.
/// @return True for finite symmetric positive semidefinite inputs.
template <std::size_t N> bool positive(const std::array<std::array<double, N>, N>& p) noexcept {
    std::array<std::array<interval::Range, N>, N> work{};
    for (std::size_t i = 0; i < N; ++i) {
        if (!std::isfinite(p[i][i]) || p[i][i] < 0.) return false;
        for (std::size_t j = 0; j < i; ++j) {
            if (!std::isfinite(p[i][j]) || p[i][j] != p[j][i]) return false;
            if (p[i][j] != 0. && !feasible(p[i][j], p[i][i], p[j][j])) return false;
            work[i][j] = p[i][j];
        }
        work[i][i] = p[i][i];
    }
    for (std::size_t i = 0; i < N; ++i) {
        if (p[i][i] == 0.) continue;
        const auto pivot = work[i][i];
        if (!pivot.finite() || pivot.lo <= 0.) return exact_positive(p);
        for (auto j = i + 1; j < N; ++j) {
            if (work[j][i].is(0.)) continue;
            const auto factor = work[j][i] / pivot;
            for (auto k = j; k < N; ++k) {
                work[k][j] = work[k][j] - factor * work[k][i];
                if (!work[k][j].finite()) return exact_positive(p);
            }
        }
    }
    return true;
}

/// @brief Evaluate [J G] Cov(x,eta) [J G]^T without assuming independent errors.
/// @param left Pre-event covariance.
/// @param model Linearized fixed-time velocity change.
/// @param right Post-event covariance.
/// @param[out] out Outward absolute residuals in SI.
/// @return False for invalid joint uncertainty, geometry or arithmetic.
bool predict(const Covariance6& left, const Jump& model, const Covariance6& right,
             Covariance6& out) noexcept {
    std::array<std::array<double, 9>, 9> joint{};
    std::array<std::array<double, 9>, 6> map{};
    for (unsigned i = 0; i < 6; ++i) {
        for (unsigned j = 0; j < 6; ++j) {
            joint[i][j] = left[i][j];
            map[i][j] = model.jacobian[i][j];
        }
        for (unsigned j = 0; j < 3; ++j) {
            joint[i][j + 6] = joint[j + 6][i] = (*model.cross)[i][j];
            map[i][j + 6] = model.mapping[i][j];
        }
        for (unsigned j = 0; j < 9; ++j)
            if (!std::isfinite(map[i][j]) || (i < 3 && map[i][j] != double(i == j))) return false;
    }
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            joint[i + 6][j + 6] = model.noise[i][j];
    if (!positive(joint)) return false;
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j <= i; ++j) {
            ExactSum difference;
            difference.add(-right[i][j]);
            for (unsigned k = 0; k < 9; ++k) {
                if (map[i][k] == 0.) continue;
                for (unsigned l = 0; l < 9; ++l)
                    difference.add(map[i][k], joint[k][l], map[j][l]);
            }
            out[i][j] = difference.magnitude();
        }
    return true;
}
} // namespace

bool valid_covariance(const Matrix6& matrix) noexcept {
    return positive(matrix);
}

/// @brief Compare exact squared distances against binary64 candidates, including subnormals.
double detail::jump_residual(const Vec3& left, const Vec3& right, const Vec3& expected) noexcept {
    constexpr auto infinity = std::numeric_limits<double>::infinity();
    ExactSum square;
    for (unsigned i = 0; i < 3; ++i) {
        if (!std::isfinite(right[i]) || !std::isfinite(left[i]) || !std::isfinite(expected[i]))
            return infinity;
        const std::array values{right[i], -left[i], -expected[i]};
        for (double a : values)
            for (double b : values)
                square.add(a, b);
    }
    if (!square.positive()) return 0.;
    // Binary64 bit patterns have numerical order on the nonnegative half-line.
    auto low = std::uint64_t{0}, high = std::bit_cast<std::uint64_t>(infinity);
    while (high - low > 1) {
        const auto middle = low + (high - low) / 2;
        const auto x = std::bit_cast<double>(middle);
        auto difference = square;
        difference.add(-x, x);
        if (difference.positive())
            low = middle;
        else
            high = middle;
    }
    return std::bit_cast<double>(high);
}

/// @brief Check the complete individual covariance and compare exact residuals to declared bounds.
Transition assess_transition(std::uint64_t object, const Boundary& b, const Covariance6& left,
                             const Covariance6& right) noexcept {
    using enum Continuity;
    Transition t{object, b.epoch, b.kind, invalid_joint, {}, b.allowance};
    if (b.kind < BoundaryKind::smooth || b.kind > BoundaryKind::gap ||
        (b.frame != Frame::gcrf && b.frame != Frame::eme2000))
        return t;
    for (double x : {b.allowance.position_m2, b.allowance.cross_m2ps, b.allowance.velocity_m2ps2})
        if (!(x >= 0.) || !std::isfinite(x)) return t;
    if (b.kind == BoundaryKind::gap) {
        t.status = gap;
        return t;
    }
    if (b.kind == BoundaryKind::estimate_reset || b.before != b.after) {
        t.status = different_history;
        return t;
    }
    if (b.stochastic_epoch) {
        t.status = missing_model;
        return t;
    }
    if (!positive(left) || !positive(right)) return t;
    Covariance6 residual{};
    if (b.jump) {
        if (b.kind != BoundaryKind::impulse) return t;
        if (!b.jump->cross) {
            t.status = missing_cross;
            return t;
        }
        if (!predict(left, *b.jump, right, residual)) return t;
    } else {
        for (unsigned i = 0; i < 6; ++i)
            for (unsigned j = 0; j <= i; ++j) {
                if (left[i][j] == right[i][j]) continue;
                ExactSum difference;
                difference.add(left[i][j]);
                difference.add(-right[i][j]);
                residual[i][j] = difference.magnitude();
            }
    }
    auto& r = t.residual;
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j <= i; ++j) {
            auto& v = i < 3 ? r.position_m2 : j < 3 ? r.cross_m2ps : r.velocity_m2ps2;
            v = std::max(v, residual[i][j]);
        }
    if (r.position_m2 > b.allowance.position_m2)
        t.status = incompatible_position_covariance;
    else if (r.cross_m2ps > b.allowance.cross_m2ps || r.velocity_m2ps2 > b.allowance.velocity_m2ps2)
        t.status =
            (!b.jump && b.kind == BoundaryKind::impulse) ? missing_model : incompatible_covariance;
    else
        t.status = b.jump && b.before ? verified : compatible;
    return t;
}
} // namespace conjkit::trajectory
