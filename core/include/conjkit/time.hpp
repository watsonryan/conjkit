/**
 * @file time.hpp
 * @brief TAI epochs and inclusive time windows for closest approach.
 * @author Watson
 */
#pragma once

#include <conjkit/errors.hpp>

#include <compare>
#include <cstdint>

namespace conjkit {

/// @brief Instant in International Atomic Time, independent of UTC conversion.
struct Instant {
    std::int64_t tai_ns; ///< Signed nanoseconds since 1970-01-01 00:00:00 TAI.

    /**
     * @brief Compare two instants without subtracting their timestamps.
     * @param left First TAI instant.
     * @param right Second TAI instant.
     * @return Chronological ordering of the two instants.
     */
    friend constexpr auto operator<=>(Instant left, Instant right) = default;
};

/// @brief Count nanoseconds between two instants without signed overflow across the origin.
/// @param first Earlier instant.
/// @param last Later instant.
/// @return Nonnegative duration in integer nanoseconds.
[[nodiscard]] constexpr std::uint64_t ns_between(Instant first, Instant last) noexcept {
    return static_cast<std::uint64_t>(last.tai_ns) - static_cast<std::uint64_t>(first.tai_ns);
}

/// @brief Subtract integer epochs before converting a local offset to binary64.
/// @param origin Local time origin.
/// @param t Epoch before or after the origin.
/// @return Signed difference in nanoseconds.
[[nodiscard]] constexpr double delta_ns(Instant origin, Instant t) noexcept {
    return t >= origin ? static_cast<double>(ns_between(origin, t))
                       : -static_cast<double>(ns_between(t, origin));
}

/// @brief Closed interval containing the time of closest approach (TCA).
class TcaWindow {
  public:
    /**
     * @brief Represent an exact TCA as a singleton interval.
     * @param t Known TAI instant of closest approach.
     * @return Window whose endpoints are both t.
     */
    [[nodiscard]] static constexpr TcaWindow point(Instant t) noexcept { return {t, t}; }

    /**
     * @brief Validate and store inclusive TCA limits.
     * @param first Earliest possible TAI instant.
     * @param last Latest possible TAI instant.
     * @return Ordered window or Fault::bad_time for reversed limits.
     */
    [[nodiscard]] static constexpr Result<TcaWindow> between(Instant first, Instant last) noexcept {
        if (last < first) return std::unexpected(Fault::bad_time);
        return TcaWindow{first, last};
    }

    /// @return Earliest possible TCA in TAI.
    [[nodiscard]] constexpr Instant earliest() const noexcept { return first_; }
    /// @return Latest possible TCA in TAI.
    [[nodiscard]] constexpr Instant latest() const noexcept { return last_; }

  private:
    /**
     * @brief Construct a window after endpoint validation.
     * @param first Inclusive lower time limit.
     * @param last Inclusive upper time limit.
     */
    constexpr TcaWindow(Instant first, Instant last) noexcept : first_(first), last_(last) {}
    Instant first_; ///< Inclusive lower endpoint in TAI.
    Instant last_;  ///< Inclusive upper endpoint in TAI.
};

} // namespace conjkit
