/**
 * @file diagnostics.cpp
 * @brief Compute spectral condition numbers, RTN uncertainties and the encounter clock angle.
 * @author Watson
 */
#include <conjkit/diagnostics.hpp>
#include "../../core/encounter_arithmetic.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace conjkit::diagnostics {
namespace {
using namespace encounter::detail;
/// @brief Degrees per radian.
constexpr double degrees = 180. / std::numbers::pi;
/// @brief Euclidean norm of an inertial vector.
/// @param v Three Cartesian components.
/// @return Vector length.
double length(const Vec3& v) noexcept {
    return std::hypot(v[0], v[1], v[2]);
}
/// @brief Convert a binary64 vector to compensated components.
/// @param v Three input components.
/// @return Expanded vector.
Row<3> expanded(const Vec3& v) noexcept {
    return {v[0], v[1], v[2]};
}
/// @brief Compute a symmetric matrix's extremal eigenvalue ratio by cyclic Jacobi sweeps.
/// @param a Validated position covariance in common axes.
/// @param semidefinite Report a singular source matrix when supported by the selected method.
/// @return Spectral condition number, positive infinity for a singular matrix or zero on failure.
double condition(Matrix<3> a, bool semidefinite) noexcept {
    const double scale = std::max({a[0][0].hi, a[1][1].hi, a[2][2].hi});
    if (semidefinite && scale == 0.) return std::numeric_limits<double>::infinity();
    if (!std::isnormal(scale) || scale <= 0) return 0.;
    for (auto& row : a)
        for (auto& x : row)
            x = x / scale;
    for (unsigned sweep = 0; sweep < 16; ++sweep) {
        bool converged = true;
        for (unsigned i = 0; i < 2; ++i)
            for (unsigned j = i + 1; j < 3; ++j) {
                const auto off = a[i][j];
                if (std::abs(off.hi) < 1.e-30) continue;
                converged = false;
                const auto gap = (a[j][j] - a[i][i]) * .5;
                const auto diagonal = root(gap * gap + off * off);
                const auto t = off / (gap + (gap.hi < 0 ? -diagonal : diagonal));
                const auto c = Wide{1.} / root(1. + t * t), s = t * c;
                a[i][i] = a[i][i] - off * t;
                a[j][j] = a[j][j] + off * t;
                a[i][j] = a[j][i] = 0.;
                const auto k = 3 - i - j;
                const auto x = a[i][k], y = a[j][k];
                a[i][k] = a[k][i] = c * x - s * y;
                a[j][k] = a[k][j] = s * x + c * y;
            }
        if (converged) {
            const auto [low, high] = std::minmax({a[0][0].hi, a[1][1].hi, a[2][2].hi});
            if (semidefinite && low == 0.) return std::numeric_limits<double>::infinity();
            if (!(low > 1.e-28)) return 0.;
            return high / low;
        }
    }
    return 0.;
}
/// @brief Project effective principal geometry into the miss and angular momentum frame.
/// @param out Result holding both the original and conditioned plane.
void directions(Circle& out) noexcept {
    const auto& p = out.principal.covariance.plane;
    if (out.geometry.miss_m == 0.) return;
    // For secondary minus primary, the plane normal is relative velocity.
    // The plotted X axis is opposite the miss, and Z is miss cross velocity.
    const double x = p.mean_m[0] / out.geometry.miss_m, y = p.mean_m[1] / out.geometry.miss_m;
    const auto& estimate = out.principal.estimate;
    const auto [major, minor] = estimate.sigma_m;
    const double scale = std::max(p.xx_m2, p.yy_m2);
    const double d = (p.xx_m2 - p.yy_m2) / scale, s = 2 * (p.xy_m2 / scale);
    const double a = x * x - y * y, b = 2 * x * y;
    const double angle = std::atan2(s * a - d * b, d * a + s * b) * .5;
    if (estimate.relative_eigengap > 64 * std::numeric_limits<double>::epsilon())
        out.clock_deg = degrees * angle;
    out.miss_sigma_m = minor / std::hypot(minor / major * std::cos(angle), std::sin(angle));
}
} // namespace

std::expected<Circle, Failure> circle(const encounter::Object& primary,
                                      const encounter::Object& secondary,
                                      const encounter::Dependence& model, encounter::Limits limits,
                                      double radius_m, pc::PrincipalOptions options) noexcept {
    if (options.mode < 1 || !options.valid()) return std::unexpected(pc::Error::invalid_input);
    limits.allow_semidefinite = options.covariance_policy == pc::CovariancePolicy::cara;
    auto projected = encounter::prepare(primary, secondary, model, limits);
    if (!projected) return std::unexpected(projected.error());
    auto result = pc::principal_circle(projected->plane, radius_m, options);
    if (!result) return std::unexpected(result.error());
    Circle out{};
    out.geometry = *projected;
    out.principal = *result;
    out.radius_m = radius_m;
    directions(out);
    const auto& [r, v] = primary.state;
    const auto& u = secondary.state.velocity_mps;
    const double nr = length(r), nv = length(v), nu = length(u);
    if (!std::isnormal(nr) || !std::isnormal(nv))
        return std::unexpected(encounter::Error::undefined_rtn);
    const auto R = normalized(expanded(r), nr), V = normalized(expanded(v), nv);
    const auto angular = perpendicular(R, V);
    if (!(inner(angular, angular).hi > std::numeric_limits<double>::epsilon()))
        return std::unexpected(encounter::Error::undefined_rtn);
    const auto N = normalized(angular);
    const Matrix<3> axes{R, perpendicular(N, R), N};
    if (nu > 0) {
        if (!std::isnormal(nu)) return std::unexpected(encounter::Error::numerical_range);
        const auto U = normalized(expanded(u), nu);
        const auto cross = perpendicular(V, U);
        out.phase_deg = degrees * std::atan2(std::sqrt(inner(cross, cross).hi), inner(V, U).hi);
    }
    auto first = encounter::inertial_covariance(primary, limits.allow_semidefinite);
    auto second = encounter::inertial_covariance(secondary, limits.allow_semidefinite);
    if (!first || !second) return std::unexpected(encounter::Error::bad_covariance);
    Matrix<3> combined{}, a{}, b{};
    const auto* cross = std::get_if<encounter::CrossCovariance>(&model);
    for (unsigned i = 0; i < 3; ++i) {
        a[i] = expanded((*first)[i]);
        b[i] = expanded((*second)[i]);
        for (unsigned j = 0; j < 3; ++j) {
            auto entry = a[i][j] + b[i][j];
            if (cross)
                entry =
                    entry - cross->primary_secondary_m2[i][j] - cross->primary_secondary_m2[j][i];
            combined[i][j] = entry;
        }
    }
    out.primary_condition = condition(a, limits.allow_semidefinite);
    out.secondary_condition = condition(b, limits.allow_semidefinite);
    out.combined_condition = condition(combined, limits.allow_semidefinite);
    const auto& p = projected->plane;
    const auto scale = std::max(p.xx_m2, p.yy_m2);
    const Wide x = Wide{p.xx_m2} / scale, y = Wide{p.yy_m2} / scale, z = Wide{p.xy_m2} / scale;
    const double major = .5 * (x.hi + y.hi + std::hypot(x.hi - y.hi, 2 * z.hi));
    const auto determinant = x * y - z * z;
    if (limits.allow_semidefinite && determinant.hi == 0. && determinant.lo == 0.)
        out.projected_condition = std::numeric_limits<double>::infinity();
    else {
        if (!(determinant.hi > 0.)) return std::unexpected(encounter::Error::numerical_range);
        out.projected_condition = major * major / determinant.hi;
        if (!std::isfinite(out.projected_condition))
            return std::unexpected(encounter::Error::numerical_range);
    }
    for (unsigned i = 0; i < 3; ++i) {
        Row<3> row{};
        for (unsigned j = 0; j < 3; ++j)
            row[j] = inner(combined[j], axes[i]);
        const auto variance = inner(row, axes[i]).hi;
        if ((!limits.allow_semidefinite && variance == 0.) || variance < 0. ||
            !std::isfinite(variance))
            return std::unexpected(encounter::Error::numerical_range);
        out.rtn_sigma_m[i] = std::sqrt(variance);
    }
    if (!(out.primary_condition >= 1. && out.secondary_condition >= 1. &&
          out.combined_condition >= 1.) ||
        (out.miss_sigma_m && !std::isnormal(*out.miss_sigma_m)))
        return std::unexpected(encounter::Error::numerical_range);
    return out;
}
} // namespace conjkit::diagnostics
