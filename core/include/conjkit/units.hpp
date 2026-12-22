/**
 * @file units.hpp
 * @brief Checked probabilities and miss distances with their original numerical representation.
 * @author Watson
 */
#pragma once

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0) ||       \
    defined(_M_FP_FAST)
#error "Conjkit measurements require strict floating point"
#endif

#include <conjkit/errors.hpp>
#include <conjkit/radius.hpp>

#include <compare>
#include <cstdint>
#include <limits>
#include <variant>

namespace conjkit {

/**
 * @brief Exact numeric value of a decimal token as coefficient times ten to the exponent.
 *
 * The host retains the original spelling, units and rounding convention.
 */
struct Decimal {
    std::int64_t coefficient; ///< Integer significand of the decimal.
    int exponent;             ///< Signed base-ten exponent.

    /**
     * @brief Compare the decimal with an exact power of ten using integer digits.
     * @param power Base-ten exponent of the threshold in the same units.
     * @return Ordering of this decimal relative to the threshold.
     */
    [[nodiscard]] constexpr std::strong_ordering compare_power_of_ten(int power) const noexcept {
        if (coefficient <= 0) return std::strong_ordering::less;
        std::int64_t order = exponent;
        std::int64_t leading = coefficient;
        bool remainder = false;
        while (leading >= 10) {
            remainder |= leading % 10 != 0;
            leading /= 10;
            ++order;
        }
        if (order != power) return order <=> power;
        return leading == 1 && !remainder ? std::strong_ordering::equal
                                          : std::strong_ordering::greater;
    }
};

/// A supplied binary value for reproducing comparisons with binary thresholds.
struct Binary64 {
    double value; ///< IEEE binary64 value in the enclosing measurement's units.
};

/// Outward bounds supplied for an unobserved quantity.
struct Enclosure {
    double low;  ///< Inclusive lower bound in the measurement's units.
    double high; ///< Inclusive upper bound in the same units.
};

/// Numeric representation and its interpretation for a single measurement.
using NumericEvidence = std::variant<Decimal, Binary64, Enclosure>;

/// Shared validation for reporting quantities with different domains.
namespace detail {
/// Measurement domain selected at compile time.
enum class Quantity {
    probability, ///< Dimensionless probability between zero and one inclusive.
    meters       ///< Nonnegative distance in meters.
};

/**
 * @brief A validated scalar or enclosure, retaining the source representation.
 * @tparam Q Measurement domain that determines units, allowed range and fault code.
 */
template <Quantity Q> class Measurement {
    /// Whether the upper endpoint of the allowed domain is one.
    static constexpr bool probability = Q == Quantity::probability;
    /// Failure code associated with the selected quantity.
    static constexpr Fault fault = probability ? Fault::bad_probability : Fault::bad_distance;

    /**
     * @brief Check a single binary endpoint against the measurement domain.
     * @param x Candidate in the units selected by Q.
     * @return True when x is finite and within the allowed range.
     */
    [[nodiscard]] static constexpr bool valid(double x) noexcept {
        return x >= 0 && x <= (probability ? 1.0 : std::numeric_limits<double>::max());
    }

  public:
    /**
     * @brief Validate an exact source decimal without rounding through binary64.
     * @param coefficient Nonnegative integer significand.
     * @param exponent Signed base-ten exponent in the quantity's units.
     * @return Exact measurement or a domain fault.
     */
    [[nodiscard]] static constexpr Result<Measurement> decimal(std::int64_t coefficient,
                                                               int exponent) noexcept {
        const Decimal value{coefficient, exponent};
        if (coefficient < 0 || (probability && value.compare_power_of_ten(0) > 0))
            return std::unexpected(fault);
        return Measurement{value};
    }

    /**
     * @brief Validate a value for binary64 comparator replay.
     * @param value Binary scalar in the units selected by Q.
     * @return Binary measurement or a domain fault.
     */
    [[nodiscard]] static constexpr Result<Measurement> binary64(double value) noexcept {
        if (!valid(value)) return std::unexpected(fault);
        return Measurement{Binary64{value}};
    }

    /**
     * @brief Validate a closed interval for comparison with an exact threshold.
     * @param low Inclusive lower bound in the units selected by Q.
     * @param high Inclusive upper bound in the same units.
     * @return Interval measurement or a fault for invalid endpoints or ordering.
     */
    [[nodiscard]] static constexpr Result<Measurement> enclosure(double low, double high) noexcept {
        if (!valid(low) || !valid(high) || low > high) return std::unexpected(fault);
        return Measurement{Enclosure{low, high}};
    }

    /// @return A copy of the validated measurement with its representation preserved.
    [[nodiscard]] constexpr NumericEvidence evidence() const noexcept { return evidence_; }

  private:
    /**
     * @brief Store evidence after domain validation.
     * @param value Validated numeric representation.
     */
    explicit constexpr Measurement(NumericEvidence value) noexcept : evidence_(value) {}
    NumericEvidence evidence_; ///< Representation selected by the checked factory.
};
} // namespace detail

/// @brief Computed probability for the collision region specified by the method.
struct CollisionProbability {
    double value; ///< Dimensionless mass in [0, 1]. Distinct from archived evidence.
    /// @brief Compare computed values without a numerical tolerance.
    /// @param other Probability for the same event.
    /// @return True for equal binary64 values.
    constexpr bool operator==(const CollisionProbability& other) const noexcept = default;
};

/// Dimensionless probability of collision in the closed interval [0, 1].
using Probability = detail::Measurement<detail::Quantity::probability>;
/// Nonnegative overall miss distance in meters.
using MissMeters = detail::Measurement<detail::Quantity::meters>;

} // namespace conjkit
