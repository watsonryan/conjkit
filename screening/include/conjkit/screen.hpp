/**
 * @file screen.hpp
 * @brief Bound separation for curved motion and test contact for constant relative velocity.
 * @author Watson
 */
#pragma once

#include <conjkit/geometry.hpp>

#include <cstdint>
#include <expected>
#include <limits>
#include <optional>
#include <string_view>
#include <variant>

/// @brief Geometric tests for secondary-minus-primary displacement in SI units.
namespace conjkit::screen {

/// @brief Closed sphere centered on the primary.
struct Sphere {
    double radius_m{}; ///< Positive radius in meters.
};

/// @brief Closed rectangular volume centered on the primary.
struct Box {
    Vec3 half_widths_m{}; ///< Positive distances in meters from center to each pair of faces.
};

/// @brief Closed ellipsoid centered on the primary.
struct Ellipsoid {
    Vec3 semi_axes_m{}; ///< Positive semi-axis lengths in meters.
};

/// @brief Screening geometry. Dimensions include any caller-specified margin.
using Volume = std::variant<Sphere, Box, Ellipsoid>;

/// @brief Faults that prevent a screening result. Retain the affected interval on any fault.
enum class Error : std::uint8_t {
    invalid_motion,         ///< Invalid time, state or motion bound.
    invalid_volume,         ///< Missing, nonpositive or nonfinite dimension.
    arithmetic_range,       ///< A required numerical bound is unavailable in binary64.
    unsupported_environment ///< The active floating-point mode fails a prerequisite.
};

/// @brief Name a screen failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_motion:
        return "invalid_motion";
    case Error::invalid_volume:
        return "invalid_volume";
    case Error::arithmetic_range:
        return "arithmetic_range";
    case Error::unsupported_environment:
        return "unsupported_environment";
    }
    return "unknown";
}

/// @brief Motion bounds for one continuous interval in a single inertial frame.
struct RelativeSegment {
    Vec3 start_m{};            ///< Initial secondary-minus-primary position in meters.
    Vec3 end_m{};              ///< Final secondary-minus-primary position in meters.
    double duration_upper_s{}; ///< Positive upper bound on the elapsed time in seconds.
    /// @brief Upper bound on the norm of each endpoint's displacement error in meters.
    double endpoint_error_upper_m{std::numeric_limits<double>::quiet_NaN()};
    /// @brief Bound on relative acceleration norm throughout the slab in meters per second squared.
    double acceleration_upper_mps2{std::numeric_limits<double>::quiet_NaN()};
};

/// @brief Squared separation and enclosing radius bounds for the whole segment.
struct Certificate {
    bool excluded{}; ///< True only if the separation bound strictly exceeds the radius bound.
    double padding_upper_m{}; ///< Upper bound on component departure from the chord in meters.
    double separation_squared_lower_m2{}; ///< Lower bound on squared range in square meters.
    double radius_squared_upper_m2{}; ///< Upper bound on squared enclosing radius in square meters.
};

/**
 * @brief Test separation using deterministic motion bounds.
 * @param segment Relative endpoint positions, duration bound and error bounds.
 * @param volume Enclosing dimensions for the entire segment, with arbitrary orientation.
 * @return Certificate or fault. Retain the interval unless the certificate proves exclusion.
 */
[[nodiscard]] std::expected<Certificate, Error> exclude(const RelativeSegment& segment,
                                                        const Volume& volume) noexcept;

/// @brief Closed interval of time offsets relative to the supplied start state.
struct Window {
    double begin_s{}; ///< Inclusive lower bound in seconds.
    double end_s{};   ///< Inclusive upper bound in seconds.
};

/// @brief Contact anywhere in the interval, including away from closest approach.
enum class Contact : std::uint8_t {
    unresolved, ///< Retain the potential contact. Numerical bounds straddle a decision.
    outside,    ///< The trajectory misses the volume for the whole interval.
    intersects  ///< At least one instant in the interval lies in the closed volume.
};

/// @brief Geometric summary for one constant-velocity relative trajectory.
struct LinearPass {
    double tca_s{};  ///< Estimated time of closest approach in seconds, zero for a plateau.
    double miss_m{}; ///< Estimated Euclidean distance in meters at tca_s.
    bool plateau{};  ///< True when every instant is a closest approach.
    Contact contact{Contact::unresolved}; ///< Result for the entire time interval.
    std::optional<Window> window; ///< Outer bounds on contact time, absent only for outside.
    Window closest_window;        ///< Enclosure of all Euclidean closest approach times.
};

/**
 * @brief Evaluate closest approach and volume contact for exact constant-velocity motion.
 * @param relative Initial secondary-minus-primary state in the fixed axes of the volume.
 * @param duration_s Positive duration in seconds. Both endpoints are included.
 * @param volume Fixed shape and dimensions, centered on the primary.
 * @return Bounded closest approach and contact result, or a fault requiring retention.
 */
[[nodiscard]] std::expected<LinearPass, Error>
linear(const CartesianState& relative, double duration_s, const Volume& volume) noexcept;

} // namespace conjkit::screen
