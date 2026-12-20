/**
 * @file ephemeris_support.hpp
 * @brief Time differences and Cartesian covariance blocks from original ephemeris samples.
 * @author Watson
 */
#pragma once
#include <conjkit/ephemeris_pc.hpp>

#include <cstdint>

/// @brief Shared source brackets and integration stages for one ephemeris comparison.
namespace conjkit::ephemeris_pc::detail {
/**
 * @brief Difference of ordered epochs without signed overflow.
 * @param start Earlier TAI instant.
 * @param end Later TAI instant.
 * @return Elapsed integer nanoseconds.
 */
inline std::uint64_t elapsed(Instant start, Instant end) noexcept {
    return static_cast<std::uint64_t>(end.tai_ns) - static_cast<std::uint64_t>(start.tai_ns);
}
} // namespace conjkit::ephemeris_pc::detail

namespace conjkit::ephemeris_pc::orbit {
/// @brief Recover the original full state covariance in Cartesian block order.
/// @param p Source sample with both blocks present.
/// @return Symmetric matrix when the original marginals are symmetric.
inline Covariance6 source_matrix(const Sample& p) noexcept {
    Covariance6 result{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            result[i][j] = (*p.position_m2)[i][j];
            result[i + 3][j] = result[j][i + 3] = p.velocity->cross_m2ps[i][j];
            result[i + 3][j + 3] = p.velocity->marginal_m2ps2[i][j];
        }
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
} // namespace conjkit::ephemeris_pc::orbit
