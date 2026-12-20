/**
 * @file errors.hpp
 * @brief Validation faults shared by measurements, time windows and reporting.
 * @author Watson
 */
#pragma once

#include <cstdint>
#include <expected>

namespace conjkit {

/// @brief Reason validation or replay could not produce a result.
enum class Fault : std::uint8_t {
    unsupported_profile, ///< Revision, service or source lacks a reporting rule.
    profile_mismatch,    ///< Eligibility belongs to a different reporting profile.
    bad_identity,        ///< An archive key is zero or both object keys are equal.
    bad_eligibility,     ///< Upstream eligibility carries an invalid enumerator.
    bad_time,            ///< The time window ends before it starts.
    time_overflow,       ///< Signed elapsed nanoseconds cannot fit in 64 bits.
    bad_distance,        ///< Miss distance is nonfinite, negative or has reversed bounds.
    bad_probability      ///< Probability is nonfinite, outside [0, 1] or has reversed bounds.
};

/**
 * @brief Checked result or the fault that prevented validation or replay.
 * @tparam T Successful result type.
 */
template <class T> using Result = std::expected<T, Fault>;

} // namespace conjkit
