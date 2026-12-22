/**
 * @file foster.hpp
 * @brief Study Gaussian encounter probabilities in miss-aligned coordinates.
 * @author Watson
 */
#pragma once

#include <conjkit/pc.hpp>
#include <conjkit/radius.hpp>

#include <array>
#include <cstdint>
#include <expected>
#include <optional>
#include <string_view>

namespace conjkit::pc {

/// @brief Closed collision region centered at zero separation.
enum class FosterRegion : std::uint8_t {
    circle,           ///< Disk with the supplied radius.
    square,           ///< Circumscribed square with half-width equal to the radius.
    equal_area_square ///< Square with the same area as the disk.
};

/// @brief Orientation policy when the miss vector vanishes.
enum class ZeroMiss : std::uint8_t {
    reject_square, ///< Require a nonzero miss for either square.
    plane_axes     ///< Align the square with the two supplied plane axes at zero miss.
};

/// @brief Ground study settings for conditioned Gaussian quadrature.
struct FosterOptions {
    static constexpr unsigned refinement_limit = 9; ///< Maximum mesh halvings.
    FosterRegion region{FosterRegion::circle};      ///< Requested collision shape.
    ZeroMiss zero_miss{ZeroMiss::reject_square};    ///< Policy for zero separation.
    unsigned max_refinements{refinement_limit};     ///< Acceptance needs at least 3 halvings.
    double relative_tolerance{1e-12}; ///< Required relative agreement on both final refinements.
    double minimum_variance_m2{};     ///< Positive override of the method floor in m².
    CovariancePolicy covariance_policy{
        CovariancePolicy::cara}; ///< Pc2D_Foster or strict validation.

    /// @brief Check the prescribed relative convergence threshold.
    /// @param tolerance Requested relative agreement.
    /// @return True for a tolerance strictly between zero and one.
    [[nodiscard]] static constexpr bool valid_tolerance(double tolerance) noexcept {
        return tolerance > 0. && tolerance < 1.;
    }
    /// @return True for a supported collision region, zero-miss convention and mesh budget.
    [[nodiscard]] constexpr bool valid_mesh() const noexcept {
        return (region == FosterRegion::circle || region == FosterRegion::square ||
                region == FosterRegion::equal_area_square) &&
               (zero_miss == ZeroMiss::reject_square || zero_miss == ZeroMiss::plane_axes) &&
               max_refinements > 0 && max_refinements <= refinement_limit;
    }
};

/// @brief Reason the requested study could not return a probability.
enum class FosterError : std::uint8_t {
    invalid_input,   ///< Invalid options, nonfinite input, or radius at or below zero.
    undefined_axis,  ///< Zero-miss square without a chosen orientation.
    covariance,      ///< Covariance indefinite, singular or too ill-conditioned.
    numerical_range, ///< Exceeded supported scales, underflow or saturated integral.
    no_convergence   ///< Mesh exhausted before two successive refinements agreed.
};

/// @brief Name a Foster integration failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(FosterError error) noexcept {
    switch (error) {
    case FosterError::invalid_input:
        return "invalid_input";
    case FosterError::undefined_axis:
        return "undefined_axis";
    case FosterError::covariance:
        return "covariance";
    case FosterError::numerical_range:
        return "numerical_range";
    case FosterError::no_convergence:
        return "no_convergence";
    }
    return "unknown";
}

/// @brief Point estimate with the geometry and integration diagnostics used to produce it.
struct FosterEstimate {
    double probability;              ///< Gaussian mass of the requested region.
    FosterRegion region;             ///< Selected collision region.
    double miss_m;                   ///< Length of the supplied projected mean in meters.
    std::array<double, 2> miss_axis; ///< Unit x axis in the original plane basis.
    double half_width_m;             ///< Radius for a disk or square half-width in meters.
    double sigma_x_m;                ///< Standard deviation along the chosen x axis, in meters.
    double conditional_sigma_m;      ///< Standard deviation of Y given X, in meters.
    double conditional_slope;        ///< Change in conditional mean Y per meter of X, in m/m.
    unsigned evaluations;            ///< Number of transformed integrand evaluations.
    double refinement_delta; ///< Last absolute change in probability, without error certification.
    std::optional<double> integral_m2{}; ///< Unnormalized integral if normal in binary64.
    Plane conditioned{};                 ///< Actual mean and covariance before miss alignment.
    bool positive_definite{};            ///< Original projected covariance was positive definite.
    bool remediated{};                   ///< A variance was raised to the requested floor.
    CovarianceAudit audit{}; ///< Input and adjusted principal variances and applied floor.
};

/**
 * @brief Integrate the conditional Gaussian over a disk or a miss-aligned square.
 * @param plane Projected mean and symmetric covariance in one orthonormal plane.
 * @param radius Positive combined hard-body radius in meters.
 * @param options Shape, zero-miss policy and integration budget.
 * @return Point estimate and diagnostics, or explicit failure without method substitution.
 * @note At zero miss the circle always uses the supplied plane axes. Both square modes
 *       require explicit selection of plane axes for that case.
 */
[[nodiscard]] std::expected<FosterEstimate, FosterError>
foster(Plane plane, HardBodyRadius radius, FosterOptions options = {}) noexcept;
} // namespace conjkit::pc
