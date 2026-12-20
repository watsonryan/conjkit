/**
 * @file symmetric_eigen.hpp
 * @brief Compensated Jacobi eigensystems for small symmetric covariance matrices.
 * @author Watson
 */
#pragma once

#include "encounter_arithmetic.hpp"
#include <algorithm>
#include <expected>

namespace conjkit::encounter::detail {
/// @brief Distinguish invalid covariance entries from arithmetic or convergence failure.
enum class EigenError {
    covariance, ///< An entry was nonfinite or the matrix was asymmetric.
    range       ///< An eigenvalue or rotation could not be resolved.
};

/// @brief Signed eigenvalues and their associated unit row vectors.
/// @tparam N Number of coordinates.
template <std::size_t N> struct Spectrum {
    std::array<double, N> values{}; ///< Eigenvalues in ascending order, without clipping.
    std::array<std::array<double, N>, N> axes{}; ///< Corresponding unit eigenvectors by row.
};

/// @brief Calculate a bounded Jacobi tangent, scaling the gap and off-diagonal together.
/// @param gap Half the second diagonal minus half the first.
/// @param off Nonzero off-diagonal entry.
/// @return Tangent of the rotation with magnitude at most one.
inline Wide tangent(Wide gap, Wide off) noexcept {
    const double scale = std::max(std::abs(gap.hi), std::abs(off.hi));
    gap = gap / scale;
    off = off / scale;
    const auto diagonal = root(gap * gap + off * off);
    return off / (gap + (gap.hi < 0 ? -diagonal : diagonal));
}

/// @brief Diagonalize a finite symmetric matrix without imposing a variance floor.
/// @tparam N Number of coordinates.
/// @tparam Scalar Binary64 or compensated entries.
/// @param source Covariance in the coordinates whose metric defines the eigenvalues.
/// @return The ordered eigensystem or an input, representability or convergence error.
template <std::size_t N, class Scalar>
std::expected<Spectrum<N>, EigenError>
symmetric_eigen(const std::array<std::array<Scalar, N>, N>& source) noexcept {
    double scale{};
    Matrix<N> a{}, axes{};
    for (std::size_t i = 0; i < N; ++i) {
        axes[i][i] = 1.;
        for (std::size_t j = 0; j < N; ++j) {
            const Wide x{source[i][j]}, y{source[j][i]};
            if (!std::isfinite(x.hi) || !std::isfinite(x.lo) || x.hi != y.hi || x.lo != y.lo)
                return std::unexpected(EigenError::covariance);
            scale = std::max(scale, std::abs(x.hi));
            a[i][j] = x;
        }
    }
    if (scale == 0.) scale = 1.;
    for (auto& row : a)
        for (auto& x : row) {
            const auto scaled = x / scale;
            if (scaled.hi == 0. && x.hi != 0.) return std::unexpected(EigenError::range);
            x = scaled;
        }
    for (unsigned sweep = 0; sweep < 32; ++sweep) {
        bool converged = true;
        for (std::size_t i = 0; i + 1 < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                const auto off = a[i][j];
                // Test this pair at compensated precision. A distant large variance
                // must not suppress a rotation inside a much smaller correlated block.
                const double local =
                    std::sqrt(std::abs(a[i][i].hi)) * std::sqrt(std::abs(a[j][j].hi));
                if (std::abs(off.hi) <= 1.e-30 * local) continue;
                converged = false;
                const auto t = tangent((a[j][j] - a[i][i]) * .5, off);
                const auto c = Wide{1.} / root(1. + t * t), s = t * c;
                a[i][i] = a[i][i] - off * t;
                a[j][j] = a[j][j] + off * t;
                a[i][j] = a[j][i] = 0.;
                for (std::size_t k = 0; k < N; ++k) {
                    const auto u = axes[i][k], v = axes[j][k];
                    axes[i][k] = c * u - s * v;
                    axes[j][k] = s * u + c * v;
                    if (k == i || k == j) continue;
                    const auto x = a[i][k], y = a[j][k];
                    a[i][k] = a[k][i] = c * x - s * y;
                    a[j][k] = a[k][j] = s * x + c * y;
                }
            }
        }
        if (!converged) continue;
        Spectrum<N> basis{};
        for (std::size_t i = 0; i < N; ++i) {
            basis.values[i] = (a[i][i] * scale).hi;
            if (!std::isfinite(basis.values[i]) || (basis.values[i] == 0. && a[i][i].hi != 0.))
                return std::unexpected(EigenError::range);
            for (std::size_t j = 0; j < N; ++j)
                basis.axes[i][j] = axes[i][j].hi;
            for (std::size_t j = i; j && basis.values[j] < basis.values[j - 1]; --j) {
                std::swap(basis.values[j], basis.values[j - 1]);
                std::swap(basis.axes[j], basis.axes[j - 1]);
            }
        }
        return basis;
    }
    return std::unexpected(EigenError::range);
}
} // namespace conjkit::encounter::detail
