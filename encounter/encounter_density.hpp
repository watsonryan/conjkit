/**
 * @file encounter_density.hpp
 * @brief Preserve density responses through the compensated encounter projection.
 * @author Watson
 */
#pragma once

#include <conjkit/encounter.hpp>
#include "core/numerics/compensated.hpp"

namespace conjkit::encounter::detail {
/// @brief Position response before scaling by the fractional density uncertainty.
struct Response {
    double sigma;       ///< Fractional standard deviation.
    Vec3 sensitivity_m; ///< Displacement in meters per unit fractional change.
};

/// @brief Construct the instantaneous RTN-to-inertial rotation with residuals.
/// @param state Nominal inertial state in SI units.
/// @return Inertial rows and RTN columns, or a degenerate-frame error.
std::expected<numerics::Matrix<3>, Error> rtn_rotation(const CartesianState& state) noexcept;

/// @brief Project a validated rank-one model without rounding an intermediate cross block.
/// @param a Primary state and marginal.
/// @param b Secondary state and marginal.
/// @param limits Linear encounter limits.
/// @param first Primary density response.
/// @param second Secondary density response.
/// @param rho Correlation of the two standardized errors.
/// @param basis Axes of both sensitivities, independent of the marginal bases.
/// @return Prepared encounter or a domain or arithmetic error.
std::expected<Prepared, Error> prepare_density(const Object& a, const Object& b, Limits limits,
                                               Response first, Response second, double rho,
                                               Basis basis = Basis::inertial) noexcept;
} // namespace conjkit::encounter::detail
