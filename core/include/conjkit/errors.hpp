/**
 * @file errors.hpp
 * @brief Validation faults shared by measurements, time windows and reporting, and error
 * propagation.
 * @author Watson
 */
#pragma once

#include <cstdint>
#include <expected>
#include <type_traits>
#include <string_view>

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

/// @brief Name a validation or replay fault for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Fault error) noexcept {
    switch (error) {
    case Fault::unsupported_profile:
        return "unsupported_profile";
    case Fault::profile_mismatch:
        return "profile_mismatch";
    case Fault::bad_identity:
        return "bad_identity";
    case Fault::bad_eligibility:
        return "bad_eligibility";
    case Fault::bad_time:
        return "bad_time";
    case Fault::time_overflow:
        return "time_overflow";
    case Fault::bad_distance:
        return "bad_distance";
    case Fault::bad_probability:
        return "bad_probability";
    }
    return "unknown";
}

/**
 * @brief Checked result or the fault that prevented validation or replay.
 * @tparam T Successful result type.
 */
template <class T> using Result = std::expected<T, Fault>;

/**
 * @brief Hand the error of a failed result to a caller, whatever the caller's value type.
 * @details Write `if (!x) return error_of(x);`. The caller's error type may be the same
 * type or any type constructible from it, such as a variant that holds it.
 * @tparam T Value type of the failed result.
 * @tparam E Error type of the failed result.
 * @param result Result that holds an error. Calling this on a value is undefined.
 * @return The error, ready to return in place of the caller's own result.
 */
template <class T, class E>
[[nodiscard]] constexpr std::unexpected<E>
error_of(const std::expected<T, E>& result) noexcept(std::is_nothrow_copy_constructible_v<E>) {
    return std::unexpected<E>(result.error());
}

} // namespace conjkit
