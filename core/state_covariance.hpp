/**
 * @file state_covariance.hpp
 * @brief Validate a six-state covariance and derive inertial blocks from instantaneous RTN axes.
 * @author Watson
 */
#pragma once

#include "frozen_rotation.hpp"
#include <conjkit/geometry.hpp>
#include <cmath>
#include <expected>
#include <optional>

namespace conjkit::encounter::detail {
/// @brief Reason a six-state covariance cannot describe a Cartesian distribution.
enum class CovarianceFault {
    invalid,         ///< Nonfinite, asymmetric, nonpositive or inconsistent entries.
    ill_conditioned, ///< A dimensionless correlation pivot is at most 1e-12.
    range            ///< The rotated matrix leaves the binary64 range.
};

/// @brief Smallest accepted dimensionless correlation pivot.
inline constexpr double covariance_pivot_floor = 1e-12;

/**
 * @brief Check the dimensionless correlation Cholesky pivots.
 * @param p SI Cartesian or RTN covariance.
 * @param allow_deterministic Accept zero velocity variance only with zero covariances.
 * @return No value for a usable matrix, otherwise the shape or conditioning fault.
 */
[[nodiscard]] inline std::optional<CovarianceFault>
covariance_fault(const Matrix6& p, bool allow_deterministic = false) noexcept {
    Matrix6 l{};
    for (int i = 0; i < 6; ++i) {
        if (allow_deterministic && i >= 3 && p[i][i] == 0.) {
            for (int j = 0; j < 6; ++j)
                if (p[i][j] != 0. || p[j][i] != 0.) return CovarianceFault::invalid;
            continue;
        }
        if (!(p[i][i] > 0) || !std::isfinite(p[i][i])) return CovarianceFault::invalid;
        for (int j = 0; j <= i; ++j) {
            if (p[j][j] == 0.) continue;
            if (!std::isfinite(p[i][j]) || p[i][j] != p[j][i]) return CovarianceFault::invalid;
            double x = i == j ? 1 : p[i][j] / std::sqrt(p[i][i]) / std::sqrt(p[j][j]);
            if (!std::isfinite(x) || std::abs(x) > 1) return CovarianceFault::invalid;
            for (int k = 0; k < j; ++k)
                x = std::fma(-l[i][k], l[j][k], x);
            if (i == j && !(x > 0)) return CovarianceFault::invalid;
            if (i == j && x <= covariance_pivot_floor) return CovarianceFault::ill_conditioned;
            l[i][j] = i == j ? std::sqrt(x) : x / l[j][j];
        }
    }
    return {};
}

/**
 * @brief Validate a covariance in instantaneous RTN axes and rotate it to the inertial frame.
 * @details The source matrix is checked before rotation, where an explicit zero velocity
 * row is still exact. A full-rank result is checked again after rotation.
 * @param source Position then velocity covariance in the object's own RTN axes, in SI units.
 * @param basis Local-to-inertial rotation from frozen_rotation() with FrozenFrame::rsw.
 * @param allow_deterministic Permit explicit zero velocity rows with zero matching columns.
 * @return Inertial covariance with exact stored symmetry, or the first fault.
 */
[[nodiscard]] inline std::expected<Matrix6, CovarianceFault>
inertial_from_rtn(const Matrix6& source, const Matrix<3>& basis,
                  bool allow_deterministic) noexcept {
    if (const auto fault = covariance_fault(source, allow_deterministic))
        return std::unexpected(*fault);
    const auto rotated = frozen_covariance(source, basis);
    if (!rotated) return std::unexpected(CovarianceFault::range);
    // An orthogonal rotation preserves rank. A source null axis can rotate away
    // from a coordinate axis, so the result cannot pass a full-rank Cholesky check.
    const bool singular = source[3][3] == 0. || source[4][4] == 0. || source[5][5] == 0.;
    if (!singular)
        if (const auto fault = covariance_fault(*rotated)) return std::unexpected(*fault);
    return *rotated;
}
} // namespace conjkit::encounter::detail
