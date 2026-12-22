/**
 * @file encounter.hpp
 * @brief Project two simultaneous Earth-centered states and their position errors into a plane.
 * @author Watson
 */
#pragma once

#include <string_view>

#include <conjkit/contracts.hpp>
#include <conjkit/geometry.hpp>
#include <conjkit/plane.hpp>

#include <variant>

/// @brief Short, rectilinear encounter preparation with constant position covariance.
namespace conjkit::encounter {
/// @brief Supported geocentric inertial frames. Both objects must use the same one.
enum class Frame {
    unspecified, ///< No frame supplied. Rejected.
    eme2000,     ///< Mean equator and equinox of J2000.
    gcrf         ///< Geocentric Celestial Reference Frame.
};

/// @brief Coordinate axes of the supplied position covariance.
enum class Basis {
    unspecified, ///< No basis supplied. Rejected.
    inertial,    ///< Same axes as the Cartesian state.
    rtn          ///< This object's radial, transverse and orbit-normal axes.
};

/// @brief An inertial state and the marginal covariance of its position error.
struct Object {
    CartesianState state;      ///< Earth-centered position and velocity in SI.
    Instant epoch;             ///< Common epoch of the state and covariance.
    Frame frame;               ///< Axes of the inertial state.
    Basis basis;               ///< Axes of the position covariance.
    Covariance3 covariance_m2; ///< Symmetric position block in m², positive definite by default.
};

/// @brief Explicit assertion that the two position errors are independent.
struct Independent {};

/// @brief Correlation between primary and secondary position errors.
struct CrossCovariance {
    Covariance3
        primary_secondary_m2; ///< E[primary error × secondary error transpose], inertial m².
};

/// @brief Explicit dependence model. The default monostate records a missing choice.
using Dependence = std::variant<std::monostate, Independent, CrossCovariance>;

/// @brief Limits chosen by the caller for the constant-velocity approximation.
struct Limits {
    double min_speed_mps;      ///< Smallest accepted relative speed in m/s, strictly positive.
    double max_abs_offset_s;   ///< Maximum absolute correction from the common epoch in seconds.
    bool allow_semidefinite{}; ///< Permit exact zero pivots for methods conditioning the plane.
};

/// @brief Projection and diagnostics of the relative state at rectilinear closest approach.
struct Prepared {
    pc::Plane plane;  ///< Projected mean and covariance for integration.
    Vec3 first_axis;  ///< Unit vector of the first plane coordinate in inertial axes.
    Vec3 second_axis; ///< Second unit vector, with normal parallel to relative velocity.
    double speed_mps; ///< Magnitude of secondary minus primary velocity in m/s.
    double offset_s;  ///< Signed correction to the common epoch in seconds.
    double miss_m;    ///< Euclidean miss distance at the corrected time in meters.
};

/// @brief Reason a state or error model cannot be used for the projection.
enum class Error {
    invalid_limits,       ///< Inconsistent or nonfinite limits.
    invalid_state,        ///< Nonfinite Cartesian state.
    frame_mismatch,       ///< Unsupported or mismatched frames.
    epoch_mismatch,       ///< Objects refer to different instants.
    undefined_rtn,        ///< Radius or angular momentum cannot define a stable RTN basis.
    bad_covariance,       ///< Invalid basis or failed symmetric positive-definiteness check.
    bad_joint_covariance, ///< Supplied cross-covariance fails the joint six-dimensional check.
    slow_encounter,       ///< Relative speed below the chosen minimum.
    outside_window,       ///< Correction exceeds the accepted time span.
    numerical_range,      ///< Arithmetic range or precision loss in a derived quantity.
    missing_dependence    ///< Neither independence nor cross-covariance was specified.
};

/**
 * @brief Identify the failed step of rectilinear encounter preparation.
 * @param error Fault returned by the encounter kernel.
 * @return Stable stage and reason for a diagnostic or validation record.
 */
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    using enum Error;
    switch (error) {
    case invalid_limits:
        return "encounter.invalid_limits";
    case invalid_state:
        return "encounter.invalid_state";
    case frame_mismatch:
        return "encounter.frame_mismatch";
    case epoch_mismatch:
        return "encounter.epoch_mismatch";
    case undefined_rtn:
        return "encounter.undefined_rtn";
    case bad_covariance:
        return "encounter.bad_covariance";
    case bad_joint_covariance:
        return "encounter.bad_joint_covariance";
    case missing_dependence:
        return "encounter.missing_dependence";
    case slow_encounter:
        return "encounter.slow_encounter";
    case outside_window:
        return "encounter.outside_window";
    case numerical_range:
        return "encounter.numerical_range";
    }
    return "encounter.unknown";
}

/**
 * @brief Rotate a position block using its own object's RTN axes if required.
 * @details RTN requires squared sine of the angle between position and velocity above
 * binary64 machine epsilon and a rotation preserving unit covariance to 64 epsilons.
 * @param body State and position covariance at the same epoch.
 * @param allow_semidefinite Permit zero variance only with zero associated residual terms.
 * @return Validated covariance in inertial axes (m²) or a preparation error.
 */
[[nodiscard]] std::expected<Covariance3, Error>
inertial_covariance(const Object& body, bool allow_semidefinite = false) noexcept;

/**
 * @brief Project secondary minus primary onto the plane perpendicular to relative velocity.
 * @details The returned axes and plane share a basis chosen for numerical stability.
 * A rotation of the projected covariance factor reduces cancellation in the narrow
 * direction. Axis orientation and signs may change with the inputs. Use both axes
 * from this result for any further projections, retaining the residual cross term.
 * @param primary Protected object.
 * @param secondary Other object at the primary epoch and in the same frame.
 * @param model Explicit independence or cross-covariance in the common inertial frame.
 * @param limits Speed and time limits for the local rectilinear model.
 * @return Projected geometry or a specific input, applicability or arithmetic error.
 * @pre The caller has established that curvature and covariance evolution are negligible.
 */
[[nodiscard]] std::expected<Prepared, Error> prepare(const Object& primary, const Object& secondary,
                                                     const Dependence& model,
                                                     Limits limits) noexcept;
} // namespace conjkit::encounter
