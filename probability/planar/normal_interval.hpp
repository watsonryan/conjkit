/**
 * @file normal_interval.hpp
 * @brief Stable normal density and narrow or far-tail interval probabilities.
 * @author Watson
 */
#pragma once
#include <cmath>
#include <numbers>

/// @brief Internal standardized Gaussian functions shared by the disk rules.
namespace conjkit::pc::normal {
/// Truncation distance in standard deviations from the normal mean.
inline constexpr double tail = 39.;
/// Standard normal density at the origin.
inline constexpr double inv_sqrt_two_pi = std::numbers::inv_sqrtpi / std::numbers::sqrt2;

/**
 * @brief Evaluate the standard normal density.
 * @param z Signed distance from the mean in standard deviations.
 * @return Density per unit standardized coordinate.
 */
inline double density(double z) noexcept {
    return inv_sqrt_two_pi * std::exp(-0.5 * z * z);
}

/**
 * @brief Integrate the standard normal density between m-h and m+h.
 * @param m Nonnegative interval center in standard deviations.
 * @param h Nonnegative interval half-width in standard deviations.
 * @return Probability of the interval.
 */
inline double interval(double m, double h) noexcept {
    if (h == 0 || m - h > tail) return 0;
    if (h * (1 + m) <= 0.025) {
        // The CDF values may round to the same double. Integrate the even
        // Taylor coefficients of the density through the sixth derivative.
        const double z = m * m, t = h * h;
        const double a = (z - 1) / 6.;
        const double b = (z * (z - 6) + 3) / 120.;
        const double c = (z * (z * (z - 15) + 45) - 15) / 5040.;
        return 2 * h * density(m) * (1 + t * (a + t * (b + t * c)));
    }
    const double lo = (m - h) / std::numbers::sqrt2;
    const double hi = (m + h) / std::numbers::sqrt2;
    if (lo < 0) return 0.5 * (std::erf(hi) + std::erf(-lo));
    return 0.5 * (std::erfc(lo) - std::erfc(hi));
}

} // namespace conjkit::pc::normal
