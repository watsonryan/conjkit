/**
 * @file orbital_metric.hpp
 * @brief Condition the three-dimensional position metric used for ephemeris overlap and flux.
 * @author Watson
 */
#pragma once

#include <conjkit/rates.hpp>
#include <conjkit/errors.hpp>
#include "core/numerics/symmetric_eigen.hpp"

#include <algorithm>
#include <cmath>

namespace conjkit::rates::detail {
/// @brief Diagonalize a scaled symmetric matrix with compensated Jacobi rotations.
/// @param source Cartesian position covariance in square meters.
/// @return Original principal variances and axes, or a numerical fault.
inline std::expected<PositionBasis, Error> principal(const Covariance3& source) noexcept {
    using namespace numerics;
    const auto basis = symmetric_eigen(source);
    if (!basis)
        return std::unexpected(basis.error() == EigenError::covariance ? Error::covariance
                                                                       : Error::numerical_range);
    return PositionBasis{basis->axes, basis->values};
}

/// @brief Apply the CARA position floor while retaining the original eigenvectors.
/// @param[in,out] position Working copy of the position block in square meters.
/// @param radius_m Combined hard-body radius in meters.
/// @param[in,out] evidence Cumulative eigenvalue diagnostics.
/// @return Principal axes and variances used by the inverse metric.
inline std::expected<PositionBasis, Error> orbital_metric(Covariance3& position, double radius_m,
                                                          Remediation& evidence) noexcept {
    const double sigma = 1.e-4 * radius_m;
    const double floor = sigma * sigma;
    if (!(radius_m > 0.) || !std::isnormal(floor)) return std::unexpected(Error::invalid_input);
    auto basis = principal(position);
    if (!basis) return error_of(basis);
    ++evidence.evaluations;
    evidence.floor_m2 = floor;
    const double smallest = basis->variance_m2[0];
    if (!evidence.minimum_eigenvalue_m2 || *evidence.minimum_eigenvalue_m2 > smallest)
        evidence.minimum_eigenvalue_m2 = smallest;
    if (smallest >= floor) return basis;
    for (auto& variance : basis->variance_m2) {
        if (variance >= floor) continue;
        variance = floor;
        ++evidence.clipped;
    }
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j <= i; ++j) {
            double entry{};
            for (unsigned k = 0; k < 3; ++k)
                entry =
                    std::fma(basis->axes[k][i] * basis->variance_m2[k], basis->axes[k][j], entry);
            if (!std::isfinite(entry)) return std::unexpected(Error::numerical_range);
            position[i][j] = position[j][i] = entry;
        }
    return basis;
}
} // namespace conjkit::rates::detail
