/**
 * @file hall_surface.hpp
 * @brief Private time reduction for orbital peak-overlap samples.
 * @author Watson
 */
#pragma once
#include <conjkit/rates.hpp>

/// @brief Shared Gaussian quadrature internals.
namespace conjkit::rates::detail {
/// @brief Unit-sphere and independently refined estimates for an orbital density peak.
struct Reduced {
    Approximation full; ///< Refined positive-weight angular integral.
    double lebedev;     ///< Degree-eleven spherical cubature.
};

/// @brief Measure one flux and retain work spent on unsuccessful angular rules.
/// @param state Cartesian Gaussian at this epoch.
/// @param radius_m Positive hard-body radius.
/// @param surface Rule settings.
/// @param[in,out] work Accumulated angular diagnostics.
/// @param policy Radius-based CARA regularization or strict validation.
/// @param[in,out] diagnostics Conditioning and radial limit decisions.
/// @return Sample estimate or a typed failure.
[[nodiscard]] std::expected<Rate, Error> measure(Gaussian state, double radius_m, Surface surface,
                                                 Work& work, Conditioning policy,
                                                 Remediation& diagnostics) noexcept;

/// @brief Integrate a frozen conditional velocity and a quadratic log density at each normal.
/// @param triple Effective Gaussian distributions one time step before, at and after the peak.
/// @param step_s Time increment in seconds.
/// @param radius_m Hard-body radius in meters.
/// @param options Angular quadrature controls.
/// @param policy Radius-based CARA regularization or strict validation.
/// @param[in,out] diagnostics Conditioning and radial limit decisions.
/// @return Estimates in count units, with moments relative to the middle sample.
[[nodiscard]] std::expected<Reduced, Error> reduce(const std::array<Gaussian, 3>& triple,
                                                   double step_s, double radius_m, Surface options,
                                                   Conditioning policy,
                                                   Remediation& diagnostics) noexcept;
} // namespace conjkit::rates::detail
