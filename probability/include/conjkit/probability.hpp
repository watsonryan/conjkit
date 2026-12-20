/**
 * @file probability.hpp
 * @brief Estimate local disk probability from two simultaneous Cartesian states.
 * @author Watson
 */
#pragma once

#include <conjkit/encounter.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/units.hpp>

#include <chrono>
#include <expected>
#include <string_view>
#include <variant>

/// @brief Local encounter probabilities with explicit physical inputs.
namespace conjkit::probability {
/// @brief Threshold for relative speed in the common inertial frame.
struct MinimumSpeed {
    double meters_per_second; ///< Positive, finite speed.
};

/// @brief Caller-selected limits of the rectilinear approximation.
struct Limits {
    MinimumSpeed minimum_speed;                   ///< Reject slower encounters.
    std::chrono::duration<double> maximum_offset; ///< Largest absolute time shift from input epoch.
};

/// @brief Input associated with a calculation error.
enum class Input {
    primary,   ///< Protected object.
    secondary, ///< Other object.
    pair,      ///< Common frame, epochs, limits, dependence or joint geometry.
    radius,    ///< Invalid combined hard-body radius.
    plane      ///< Projected Gaussian or quadrature.
};

/// @brief Original kernel error with the two source epochs.
struct Failure {
    Input input;                                     ///< Affected input.
    Instant primary_epoch;                           ///< Protected object epoch in TAI.
    Instant secondary_epoch;                         ///< Other object epoch in TAI.
    std::variant<encounter::Error, pc::Error> cause; ///< Original stage and reason.

    /// @return Stable diagnostic name including the calculation stage.
    [[nodiscard]] constexpr std::string_view name() const noexcept {
        return std::visit([](auto error) { return error_name(error); }, cause);
    }
};

/// @brief Local disk result with full projection and quadrature diagnostics.
struct Disk {
    encounter::Prepared geometry; ///< Projected distribution and corrected closest approach.
    pc::Estimate integral;        ///< Disk mass, convergence diagnostics and rounding flags.

    /// @return Probability for this disk, distinct from an entry count or upper bound.
    [[nodiscard]] constexpr CollisionProbability probability() const noexcept {
        return {integral.probability};
    }
};

/// @brief Project two objects and integrate a disk in the encounter plane.
/// @pre Curvature and covariance evolution are negligible over the local encounter.
/// @param primary Protected object with position covariance in inertial or RTN axes.
/// @param secondary Other object at the same TAI epoch in the same inertial frame.
/// @param radius Combined hard-body radius in meters.
/// @param dependence Independence or an inertial position cross-covariance in m².
/// @param limits Minimum relative speed and maximum time correction.
/// @return Disk probability and diagnostics or the failed input, epochs and kernel reason.
[[nodiscard]] inline std::expected<Disk, Failure>
disk(const encounter::Object& primary, const encounter::Object& secondary, HardBodyRadius radius,
     const encounter::Dependence& dependence, Limits limits) noexcept {
    const auto geometry =
        encounter::prepare(primary, secondary, dependence,
                           {limits.minimum_speed.meters_per_second, limits.maximum_offset.count()});
    if (!geometry) {
        Input input = Input::pair;
        const auto error = geometry.error();
        if (error == encounter::Error::invalid_state || error == encounter::Error::bad_covariance ||
            error == encounter::Error::undefined_rtn) {
            const auto first = encounter::inertial_covariance(primary);
            input = !first && first.error() == error ? Input::primary : Input::secondary;
        }
        return std::unexpected(Failure{input, primary.epoch, secondary.epoch, error});
    }
    const auto integral = pc::disk(geometry->plane, radius.meters);
    if (!integral) {
        const auto input =
            integral.error() == pc::Error::invalid_input ? Input::radius : Input::plane;
        return std::unexpected(Failure{input, primary.epoch, secondary.epoch, integral.error()});
    }
    return Disk{*geometry, *integral};
}
} // namespace conjkit::probability
