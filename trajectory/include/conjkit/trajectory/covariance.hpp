/**
 * @file covariance.hpp
 * @brief Individual covariance limits and conditioning at trajectory boundaries.
 * @author Watson
 */
#pragma once

#include <conjkit/geometry.hpp>
#include <conjkit/time.hpp>
#include <array>
#include <cstdint>
#include <optional>

namespace conjkit::trajectory {
/// @brief Check the supplied full state covariance before any transport or conditioning.
/// @param matrix Cartesian covariance in position, velocity order.
/// @return True for finite, symmetric positive semidefinite inputs, including exact zero modes.
[[nodiscard]] bool valid_covariance(const Matrix6& matrix) noexcept;

/// @brief Meaning of a declared join between consecutive source blocks.
enum class BoundaryKind {
    smooth,         ///< Identical physical state on either side.
    impulse,        ///< Deterministic epoch with a possible velocity jump.
    finite_burn,    ///< Edge of an already propagated finite-duration segment.
    estimate_reset, ///< New orbit solution, even if the means agree.
    gap             ///< No support across this transition.
};

/// @brief Three-component execution error mapped into a Cartesian state.
using Mapping = std::array<Vec3, 6>;

/// @brief Linearized instantaneous transition in Cartesian SI coordinates.
struct Jump {
    Matrix6 jacobian{};          ///< State derivative J, including identity position rows.
    Mapping mapping{};           ///< Execution derivative G, with zero position rows.
    std::array<Vec3, 3> noise{}; ///< Marginal covariance Q of the execution errors.
    std::optional<Mapping>
        cross{}; ///< C between pre-burn state and execution errors, including explicit zero.
};

/// @brief Absolute componentwise errors from source precision and transformations.
struct Precision {
    double position_m2{};    ///< Position block.
    double cross_m2ps{};     ///< Mixed position and velocity blocks.
    double velocity_m2ps2{}; ///< Velocity block.
};

/// @brief Describe the supplied one-sided states. Normalization does not apply a burn.
struct Boundary {
    Instant epoch{};     ///< Common TAI epoch, or the later edge of a gap.
    BoundaryKind kind{}; ///< Declared physical event.
    ReferenceFrame
        frame{}; ///< Common Cartesian axes for the limits and any supplied delta velocity.
    std::optional<Vec3> delta_mps{}; ///< Signed right minus left velocity in meters per second.
    double velocity_error_mps{};     ///< Declared norm allowance for the velocity difference.
    std::uint64_t before{};          ///< History before the join, zero if unspecified.
    std::uint64_t after{};           ///< History after the join, zero if unspecified.
    std::optional<Jump> jump{};      ///< Known-time linear covariance model, when supplied.
    Precision allowance{}; ///< Combined absolute block allowances including transformation errors.
    bool stochastic_epoch{}; ///< Timing uncertainty requires a different model.
};

/// @brief Assessment of one object's conditioning and Cartesian covariance.
enum class Continuity {
    verified,           ///< The supplied model reproduces all blocks.
    compatible,         ///< Identical covariance limits, without execution verification.
    missing_covariance, ///< At least one limit is unavailable.
    incompatible_position_covariance, ///< A deterministic-time impulse cannot change position
                                      ///< variance.
    incompatible_covariance,          ///< Mixed or velocity blocks disagree with the model.
    different_history,                ///< Distribution conditioned on different information.
    invalid_joint,                    ///< Invalid covariance or jump matrices.
    missing_cross,                    ///< Execution cross covariance was not supplied.
    missing_model,                    ///< Unsupported timing or missing model for a change.
    gap                               ///< No continuous interpolation is claimed.
};

/// @brief Retained per-object diagnostic for a pair of limits.
struct Transition {
    std::uint64_t object{}; ///< Affected archive object.
    Instant epoch{};        ///< Exact common TAI boundary.
    BoundaryKind kind{};    ///< Source event class.
    Continuity status{};    ///< Distribution assessment.
    Precision residual{};   ///< Largest absolute discrepancy per SI block.
    Precision allowance{};  ///< Supplied accuracy contract per SI block.
    bool delta_checked{};   ///< A supplied signed velocity difference was checked.
    /// @return Whether the two limits can contribute to one entry-count study.
    [[nodiscard]] bool compatible() const noexcept {
        return status == Continuity::verified || status == Continuity::compatible;
    }
};

/// @brief Test one known-time jump on the individual covariance limits before differencing objects.
/// @param object Source object ID.
/// @param boundary Physical and statistical metadata.
/// @param left Earlier limit in Cartesian SI units.
/// @param right Later limit in Cartesian SI units.
/// @return Residuals and a typed compatibility conclusion.
[[nodiscard]] Transition assess_transition(std::uint64_t object, const Boundary& boundary,
                                           const Covariance6& left,
                                           const Covariance6& right) noexcept;
} // namespace conjkit::trajectory
