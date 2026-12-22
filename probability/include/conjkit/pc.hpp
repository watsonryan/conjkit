/**
 * @file pc.hpp
 * @brief Gaussian mass in a circular or square encounter region.
 * @author Watson
 */
#pragma once

#include <string_view>

#include <conjkit/covariance_policy.hpp>
#include <conjkit/plane.hpp>
#include <conjkit/radius.hpp>

#include <cmath>
#include <cstdint>
#include <expected>
#include <optional>

namespace conjkit::pc {

/// @brief Clipping rules specific to the projected two-dimensional distribution.
enum class Conditioning : std::uint8_t {
    principal, ///< PcCircle requires at least one positive principal variance.
    foster,    ///< Pc2D_Foster clips both principal variances against a radius-based floor.
    elrod      ///< PcElrod attempts repair only for a failed positive-definiteness check.
};
/// @brief The original and selected principal variances of one projected distribution.
struct CovarianceAudit {
    std::array<double, 2> original_variances_m2{}; ///< Major then minor before conditioning.
    std::array<double, 2> adjusted_variances_m2{}; ///< Major then minor after clipping.
    double floor_m2{};         ///< Applied threshold in square meters, or zero for no threshold.
    bool positive_definite{};  ///< Both input variances were positive.
    bool remediated{};         ///< At least one variance was increased.
    CovariancePolicy policy{}; ///< Requested handling of the projected covariance.
    bool explicit_floor{};     ///< A caller-specified positive floor replaced the method default.
};

/** @brief Reason a probability estimate is unavailable. */
enum class Error : std::uint8_t {
    invalid_input,         ///< Nonfinite input or nonpositive radius.
    not_positive_definite, ///< Covariance has a nonpositive eigenvalue.
    ill_conditioned,       ///< Minor to major variance ratio is at most 1e-10.
    ambiguous_axes,        ///< Principal square orientation is unresolved for an offset mean.
    numerical_range,       ///< Standardized geometry or result exceeds numerical limits.
    no_convergence,        ///< Quadrature exhausted its refinement budget.
    underflow,             ///< Computed mass vanished or fell below the normal range.
    saturation             ///< Computed mass reached one without a supporting closed form.
};

/**
 * @brief Identify a disk computation failure.
 * @param error Fault returned by the probability estimator.
 * @return Stable stage and reason for a diagnostic or validation record.
 */
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    using enum Error;
    switch (error) {
    case invalid_input:
        return "pc.invalid_input";
    case not_positive_definite:
        return "pc.not_positive_definite";
    case ill_conditioned:
        return "pc.ill_conditioned";
    case ambiguous_axes:
        return "pc.ambiguous_axes";
    case numerical_range:
        return "pc.numerical_range";
    case underflow:
        return "pc.underflow";
    case saturation:
        return "pc.saturation";
    case no_convergence:
        return "pc.no_convergence";
    }
    return "pc.unknown";
}

/**
 * @brief Point estimate and numerical diagnostics.
 *
 * No field provides a certified error bound. The caller determines the
 * applicability of the linear encounter and Gaussian assumptions.
 */
struct Estimate {
    double probability;                    ///< Dimensionless mass, rounded to binary64.
    std::array<double, 2> sigma_m;         ///< Major then minor standard deviation in meters.
    std::array<double, 2> absolute_mean_m; ///< Absolute mean in meters, ordered as sigma_m.
    double relative_eigengap;              ///< Eigenvalue separation divided by major variance.
    unsigned evaluations;                  ///< Total quadrature nodes, zero for a closed form.
    double refinement_delta; ///< Last absolute probability change, zero for closed forms.
    std::optional<double> log_complement{}; ///< Centered isotropic log(1-Pc) before rounding.
    bool rounded_one{}; ///< Centered isotropic disk whose complement is lost in binary64.
};

/**
 * @brief Estimate Gaussian probability inside a disk centered at zero separation.
 * @param plane Projected relative position mean and positive-definite covariance.
 * @param radius Positive combined hard-body radius in meters.
 * @return Disk estimate and diagnostics or the reason the estimate is unavailable.
 */
[[nodiscard]] std::expected<Estimate, Error> disk(Plane plane, HardBodyRadius radius) noexcept;

/**
 * @brief Estimate mass inside the circumscribed square aligned with covariance eigenvectors.
 * @param plane Projected relative position mean and positive-definite covariance.
 * @param radius Positive combined hard-body radius in meters, equal to the square half-width.
 * @return Square estimate and diagnostics or the reason the estimate is unavailable.
 * @note An offset mean requires sufficiently distinct covariance eigenvalues.
 */
[[nodiscard]] std::expected<Estimate, Error> principal_square(Plane plane,
                                                              HardBodyRadius radius) noexcept;

/// @brief Evaluate the principal square with the same area as the collision disk.
/// @param plane Encounter plane at closest approach.
/// @param radius Positive combined disk radius in meters.
/// @return Square mass and principal diagnostics or a numerical or input failure.
[[nodiscard]] std::expected<Estimate, Error>
principal_equal_area_square(Plane plane, HardBodyRadius radius) noexcept;
/// @brief Conditioned moments retaining input definiteness and any explicit repair.
struct Conditioned {
    Plane plane;             ///< Actual moments in the original orthonormal basis.
    bool positive_definite;  ///< Input covariance was positive definite.
    bool remediated;         ///< One or both variances were increased.
    CovarianceAudit audit{}; ///< Original and selected principal variances in square meters.
};
/// @brief Check projected covariance and optionally floor its principal variances.
/// @param plane Supplied mean and covariance.
/// @param minimum_variance_m2 Nonnegative eigenvalue floor. Zero rejects nonpositive eigenvalues.
/// @return Conditioned or unchanged moments or the reason they cannot be used.
[[nodiscard]] std::expected<Conditioned, Error> condition(Plane plane,
                                                          double minimum_variance_m2 = 0.) noexcept;
/// @brief Apply a named method's projected covariance policy before integration.
/// @param plane Supplied relative moments at closest approach.
/// @param radius Combined positive hard-body radius in meters.
/// @param method Method-specific clipping rule.
/// @param policy CARA method defaults or strict input validation.
/// @param minimum_variance_m2 Optional positive override in m², incompatible with strict mode.
/// @return Usable moments and variance diagnostics, or a typed failure.
[[nodiscard]] std::expected<Conditioned, Error> condition(Plane plane, HardBodyRadius radius,
                                                          Conditioning method,
                                                          CovariancePolicy policy,
                                                          double minimum_variance_m2 = 0.) noexcept;
/// @brief Check the optional eigenvalue floor for all projected Gaussian methods.
/// @param floor Variance in square meters. Zero disables repair.
/// @return True for a finite nonnegative floor.
[[nodiscard]] inline bool valid_floor(double floor) noexcept {
    return std::isfinite(floor) && floor >= 0.;
}
/// @brief Check for conflicting covariance settings and unsupported enum values.
/// @param policy Requested projected covariance handling.
/// @param floor Optional explicit clipping threshold in square meters.
/// @return True for a valid policy and compatible finite threshold.
[[nodiscard]] inline bool valid_policy(CovariancePolicy policy, double floor = 0.) noexcept {
    return (policy == CovariancePolicy::cara && valid_floor(floor)) ||
           (policy == CovariancePolicy::strict && floor == 0.);
}

/// @brief Region and quadrature rule of the principal-axis method.
enum class PrincipalRule : std::uint8_t {
    circumscribed_square, ///< Square of half-width R aligned with the principal axes.
    equal_area_square,    ///< Principal square with the area of the disk.
    adaptive_disk,        ///< Disk by adaptive chord quadrature.
    fixed_disk            ///< Disk by a rule with a fixed number of nodes.
};

/// @brief One principal-axis rule, with the node count of a fixed rule.
/// @details CARA writes this choice as one integer: -1 for the circumscribed square, 0 for
/// the equal-area square, 1 for the adaptive disk and any larger value for a fixed order.
struct PrincipalMode {
    static constexpr int min_order = 2;            ///< Smallest fixed order.
    static constexpr int max_order = 65536;        ///< Largest fixed order.
    PrincipalRule rule{PrincipalRule::fixed_disk}; ///< Region and rule to evaluate.
    int order{64}; ///< Nodes of a fixed rule, 2 through 65536. Zero for every other rule.

    /// @return The circumscribed principal square.
    [[nodiscard]] static constexpr PrincipalMode circumscribed_square() noexcept {
        return {PrincipalRule::circumscribed_square, 0};
    }
    /// @return The principal square with the area of the disk.
    [[nodiscard]] static constexpr PrincipalMode equal_area_square() noexcept {
        return {PrincipalRule::equal_area_square, 0};
    }
    /// @return The disk by adaptive chord quadrature.
    [[nodiscard]] static constexpr PrincipalMode adaptive() noexcept {
        return {PrincipalRule::adaptive_disk, 0};
    }
    /// @brief Select the disk by a fixed rule.
    /// @param order Number of nodes. valid() reports whether it is in range.
    /// @return The fixed rule of that order.
    [[nodiscard]] static constexpr PrincipalMode fixed(int order) noexcept {
        return {PrincipalRule::fixed_disk, order};
    }
    /// @brief Read CARA's single integer.
    /// @param mode -1, 0, 1 or a fixed order from 2 through 65536.
    /// @return The corresponding rule, or no value for any other integer.
    [[nodiscard]] static constexpr std::optional<PrincipalMode> from_cara(int mode) noexcept {
        if (mode == -1) return circumscribed_square();
        if (mode == 0) return equal_area_square();
        if (mode == 1) return adaptive();
        if (mode >= min_order && mode <= max_order) return fixed(mode);
        return {};
    }
    /// @return CARA's single integer for this rule. Meaningful only for a valid mode.
    [[nodiscard]] constexpr int cara() const noexcept {
        return rule == PrincipalRule::circumscribed_square ? -1
               : rule == PrincipalRule::equal_area_square  ? 0
               : rule == PrincipalRule::adaptive_disk      ? 1
                                                           : order;
    }
    /// @return True for either disk rule and false for a square.
    [[nodiscard]] constexpr bool disk() const noexcept {
        return rule == PrincipalRule::adaptive_disk || rule == PrincipalRule::fixed_disk;
    }
    /// @return True for a known rule whose order is in range, or zero when it has none.
    [[nodiscard]] constexpr bool valid() const noexcept {
        if (rule == PrincipalRule::fixed_disk) return order >= min_order && order <= max_order;
        return rule <= PrincipalRule::adaptive_disk && order == 0;
    }
    /// @brief Compare the rule and the order.
    /// @param other Mode to compare.
    /// @return True when both select the same rule and order.
    constexpr bool operator==(const PrincipalMode& other) const noexcept = default;
};

/// @brief Controls for principal-axis quadrature and its square approximations.
struct PrincipalOptions {
    PrincipalMode mode{};         ///< Rule to evaluate. The default is the fixed order 64.
    bool adaptive_fallback{true}; ///< Use adaptive chords when the fixed rule is unresolved.
    double minimum_variance_m2{}; ///< Positive override of the method floor in m².
    CovariancePolicy covariance_policy{CovariancePolicy::cara}; ///< PcCircle or strict validation.

    /// @return True for a supported principal mode and a finite nonnegative variance floor.
    [[nodiscard]] bool valid() const noexcept {
        return mode.valid() && valid_policy(covariance_policy, minimum_variance_m2);
    }
};
/// @brief Principal probability with retained mode selection and conditioned Gaussian.
struct PrincipalEstimate {
    Estimate estimate;            ///< Calculated mass, principal geometry and total node usage.
    Conditioned covariance;       ///< Conditioned moments and original definiteness.
    PrincipalMode requested_mode; ///< Original request including square modes.
    PrincipalMode effective_mode; ///< Rule used for the reported probability.
    bool fallback;                ///< Adaptive calculation after rejection of a fixed rule.
    bool clip_bound;              ///< Major-axis width triggered the four-sigma test.
};
/// @brief Integrate in principal axes or evaluate one of the two explicitly requested squares.
/// @param plane Projected Gaussian in SI units.
/// @param radius Positive combined radius in meters.
/// @param options Shape, integration and repair settings.
/// @return Mass with diagnostics or a typed failure.
[[nodiscard]] std::expected<PrincipalEstimate, Error>
principal_circle(Plane plane, HardBodyRadius radius, PrincipalOptions options = {}) noexcept;
} // namespace conjkit::pc
