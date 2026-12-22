/**
 * @file uncertainty.cpp
 * @brief Evaluate rank-one error models with explicit residual and joint covariance checks.
 * @author Watson
 */
#include <conjkit/uncertainty.hpp>
#include <conjkit/errors.hpp>
#include "screening/encounter/encounter_density.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace conjkit::uncertainty {
namespace {
/// @brief Subtract the common variance before rounding either one-sigma displacement.
/// @param covariance Marginal covariance entry.
/// @param sigma Fractional standard deviation of the common driver.
/// @param first Sensitivity on the row axis.
/// @param second Sensitivity on the column axis.
/// @return Residual covariance entry, rounded after cancellation.
double residual(double covariance, double sigma, double first, double second) noexcept {
    using numerics::Wide;
    return (Wide{covariance} - (Wide{sigma} * first) * (Wide{sigma} * second)).hi;
}

/// @brief Validate the unshared residual covariance after subtracting one density response.
/// @param body Marginal state distribution.
/// @param driver Density deviation and corresponding state derivative.
/// @return Inertial one-sigma displacement or a model error.
std::expected<Vec3, Failure> response(encounter::Object body, Driver driver) noexcept {
    if (!(driver.sigma > 0) || !std::isfinite(driver.sigma)) return std::unexpected(Error::invalid);
    const auto covariance = encounter::inertial_covariance(body);
    if (!covariance) return error_of(covariance);
    auto shift = driver.sensitivity_m;
    for (auto& v : shift) {
        const auto before = v;
        v *= driver.sigma;
        if (!std::isfinite(v) || (before != 0 && v == 0)) return std::unexpected(Error::invalid);
    }
    body.basis = encounter::Basis::inertial;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            body.covariance_m2[i][j] = residual((*covariance)[i][j], driver.sigma,
                                                driver.sensitivity_m[i], driver.sensitivity_m[j]);
    if (!encounter::inertial_covariance(body)) return std::unexpected(Error::residual);
    return shift;
}
/// @brief Pack blocks in the SI Cartesian ordering used by the full cross covariance.
/// @param state Cartesian marginal in the common inertial axes.
/// @return Symmetric matrix if and only if the supplied diagonal blocks are symmetric.
Matrix6 pack(const rates::Gaussian& state) noexcept {
    Matrix6 c{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            c[i][j] = state.position_m2[i][j];
            c[i + 3][j] = c[j][i + 3] = state.velocity_position_m2ps[i][j];
            c[i + 3][j + 3] = state.velocity_m2ps2[i][j];
        }
    return c;
}
/// @brief Test a covariance by scaled, compensated symmetric elimination.
/// @tparam N Number of scalar state variables.
/// @param a Covariance, potentially including exact deterministic directions.
/// @return True when all pivots are resolved positive or exact zero with a zero column.
template <std::size_t N> bool semidefinite(const std::array<std::array<double, N>, N>& a) noexcept {
    using numerics::Wide;
    numerics::Matrix<N> w{};
    std::array<double, N> scales{};
    for (std::size_t i = 0; i < N; ++i) {
        if (!(a[i][i] >= 0 && std::isfinite(a[i][i]))) return false;
        scales[i] = a[i][i] == 0 ? 1. : std::sqrt(a[i][i]);
        for (std::size_t j = 0; j <= i; ++j) {
            if (!std::isfinite(a[i][j]) || a[i][j] != a[j][i]) return false;
            const auto v = Wide{a[i][j]} / scales[i] / scales[j];
            if (!std::isfinite(v.hi) || (v.hi == 0 && a[i][j] != 0)) return false;
            w[i][j] = v;
        }
    }
    for (std::size_t k = 0; k < N; ++k) {
        const auto pivot = w[k][k];
        if (pivot.hi == 0.) {
            for (std::size_t i = k + 1; i < N; ++i)
                if (w[i][k].hi != 0.) return false;
            continue;
        }
        if (!(pivot.hi > 64 * std::numeric_limits<double>::epsilon() && std::isfinite(pivot.hi)))
            return false;
        for (std::size_t i = k + 1; i < N; ++i) {
            const auto f = w[i][k] / pivot;
            for (std::size_t j = k + 1; j <= i; ++j)
                w[i][j] = w[i][j] - f * w[j][k];
        }
    }
    return true;
}
/// @brief Check that the supplied marginal contains the entire modeled common mode.
/// @param c Full marginal.
/// @param driver One density uncertainty and its sensitivity.
/// @return One-sigma displacement, or a driver or residual error.
std::expected<std::array<double, 6>, Failure> displacement(Matrix6 c, StateDriver driver) noexcept {
    if (!(driver.sigma >= 0) || !std::isfinite(driver.sigma))
        return std::unexpected(Error::invalid);
    if (!semidefinite(c)) return std::unexpected(Error::covariance);
    auto shift = driver.sensitivity;
    for (auto& v : shift) {
        const double original = v;
        v *= driver.sigma;
        if (!std::isfinite(v) || (v == 0 && original != 0 && driver.sigma != 0))
            return std::unexpected(Error::invalid);
    }
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            c[i][j] = residual(c[i][j], driver.sigma, driver.sensitivity[i], driver.sensitivity[j]);
    if (!semidefinite(c)) return std::unexpected(Error::residual);
    return shift;
}
/// @brief Extract a position-only input for the compensated encounter projection.
/// @param state Distribution with frame and epoch.
/// @return Inertial position projection input.
encounter::Object position(const State& state) noexcept {
    return {state.distribution.mean, state.epoch, state.frame, encounter::Basis::inertial,
            state.distribution.position_m2};
}
/// @brief Check a symmetric marginal independently of the combined matrix.
/// @param c Marginal covariance.
/// @return True if both positive pivots can be resolved.
bool valid(Block c) noexcept {
    if (!(c.xx > 0 && c.yy > 0) || !std::isfinite(c.xx) || !std::isfinite(c.yy)) return false;
    const double corr = c.xy / std::sqrt(c.xx) / std::sqrt(c.yy);
    return std::abs(corr) < 1 - 64 * std::numeric_limits<double>::epsilon();
}
/// @brief Combine independently scaled projected errors.
/// @param p Baseline plane data.
/// @param change Object whose standard deviation is altered.
/// @param scale Factor on the selected standard deviations.
/// @return Plane for the new distribution.
pc::Plane combined(Pair p, Object change, double scale) noexcept {
    const double a = change == Object::secondary ? 1 : scale * scale;
    const double b = change == Object::primary ? 1 : scale * scale;
    return {p.mean_m, a * p.primary.xx + b * p.secondary.xx, a * p.primary.xy + b * p.secondary.xy,
            a * p.primary.yy + b * p.secondary.yy};
}
/// @brief Compute the squared Mahalanobis separation using a triangular solve.
/// @param c One positive definite marginal.
/// @param m Mean separation in meters.
/// @return Dimensionless squared distance.
double distance(Block c, std::array<double, 2> m) noexcept {
    // Normalize first so the second pivot remains resolvable for subnormal variances.
    const double a = std::sqrt(c.xx), b = std::sqrt(c.yy), corr = c.xy / a / b;
    const double x = m[0] / a;
    const double y = std::fma(-corr, x, m[1] / b) / std::sqrt(std::fma(-corr, corr, 1.));
    return x * x + y * y;
}
/// @brief Project one inertial marginal onto the supplied encounter axes.
/// @param c Inertial position covariance.
/// @param plane Plane for the combined nominal pair.
/// @return First, mixed and second projected variances.
Block projected(const Covariance3& c, const encounter::Prepared& plane) noexcept {
    using numerics::Wide;
    auto entry = [&](const Vec3& x, const Vec3& y) {
        Wide v{};
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j)
                v = v + Wide{x[i]} * c[i][j] * y[j];
        return v.hi;
    };
    const auto& x = plane.first_axis;
    const auto& y = plane.second_axis;
    return {entry(x, x), entry(x, y), entry(y, y)};
}
/// @brief Check for an exactly deterministic marginal.
/// @param c Projected position covariance.
/// @return True only for the zero matrix.
bool zero(Block c) noexcept {
    return c.xx == 0 && c.xy == 0 && c.yy == 0;
}
/// @brief Evaluate a scaled disk, retaining analytical limits separately.
/// @param p Original independent pair.
/// @param r Hard-body radius in meters.
/// @param change Selected standard deviations.
/// @param f Common scale on the selected standard deviations.
/// @return Profile row or disk evaluation error.
std::expected<ScaleSample, Failure> sample(Pair p, double r, Object change, double f) noexcept {
    const auto plane = combined(p, change, f);
    const double d = std::hypot(p.mean_m[0], p.mean_m[1]);
    if (f == 0 && plane.xx_m2 == 0 && plane.yy_m2 == 0)
        return ScaleSample{0., d < r ? 1. : d > r ? 0. : .5, Source::limit};
    const auto estimate = pc::disk(plane, HardBodyRadius{r});
    if (estimate)
        return ScaleSample{f, estimate->probability,
                           estimate->rounded_one ? Source::rounded : Source::disk};
    // Away from the boundary, leaving or reaching the disk requires a
    // standard 2-D Gaussian norm of at least |d-r|/sqrt(trace(C)).
    // The exact survival function there is exp(-z²/2).
    if ((estimate.error() == pc::Error::numerical_range ||
         estimate.error() == pc::Error::saturation || estimate.error() == pc::Error::underflow) &&
        std::isfinite(d) && valid({plane.xx_m2, plane.xy_m2, plane.yy_m2})) {
        const double z = (d - r) / std::sqrt(plane.xx_m2 + plane.yy_m2);
        if (z >= 40.) return ScaleSample{f, 0., Source::rounded};
        if (z <= -9.) return ScaleSample{f, 1., Source::rounded};
    }
    return error_of(estimate);
}
/// @brief Search a single scaling direction, keeping every numerical probe.
/// @param p Independent projected pair.
/// @param r Hard-body radius in meters.
/// @param choice Standard deviations to vary.
/// @param options Profile settings.
/// @param nominal Unchanged probability.
/// @return A converged or work-limited profile, or an evaluation error.
std::expected<Profile, Failure> profile(Pair p, double r, Object choice, DilutionOptions options,
                                        ScaleSample nominal) {
    Profile result{choice, {nominal}};
    auto& rows = result.trials;
    auto probe = [&](double f) -> std::expected<double, Failure> {
        auto q = sample(p, r, choice, f);
        if (!q) return error_of(q);
        if (q->probability > rows[result.peak].probability) result.peak = rows.size();
        rows.push_back(*q);
        return q->probability;
    };
    const auto endpoint = probe(0.);
    if (!endpoint) return error_of(endpoint);
    const bool constant = (choice == Object::primary && zero(p.primary)) ||
                          (choice == Object::secondary && zero(p.secondary));
    if (constant || (rows.back().source == Source::limit && *endpoint >= .5) || *endpoint == 1.) {
        result.converged = true;
    } else {
        // Look for a clear decrease beyond the best sample, or resolve the
        // plateau at zero. Never infer a maximum from budget exhaustion.
        for (double ratio : {.5, 2.}) {
            if (ratio > 1. && !options.search_growth) break;
            double last = nominal.probability;
            for (double f = ratio;; f *= ratio) {
                if (rows.size() >= options.budget || !std::isnormal(f * f)) return result;
                auto q = probe(f);
                if (!q) return error_of(q);
                const auto best = rows[result.peak].probability;
                if ((*q <= last && *q < best * .9) ||
                    (ratio < 1. && std::abs(*q - *endpoint) <= 1.e-12 * best) ||
                    (ratio > 1. && *q == 0. && last > 0.))
                    break;
                last = *q;
            }
        }
        const double best = rows[result.peak].sigma_factor;
        if (best == 0.)
            result.converged = true;
        else {
            double lo = std::log(best * .5);
            double hi = std::log(options.search_growth ? best * 2. : std::min(1., best * 2.));
            while (hi - lo > options.tolerance) {
                if (rows.size() + 2 > options.budget) return result;
                const auto l = std::lerp(lo, hi, 1. / 3.), h = std::lerp(lo, hi, 2. / 3.);
                if (!(lo < l && l < h && h < hi)) return result;
                const auto left = probe(std::exp(l)), right = probe(std::exp(h));
                if (!left || !right) return std::unexpected(!left ? left.error() : right.error());
                if (*left < *right)
                    lo = l;
                else
                    hi = h;
            }
            result.converged = true;
        }
    }
    const auto& winner = rows[result.peak];
    result.diluted = winner.sigma_factor < 1. && winner.probability - nominal.probability >
                                                     options.threshold * winner.probability;
    return result;
}
/// @brief Intermediate Frisbee model independent of the collision region.
struct Modification {
    Object changed;  ///< Selected missing or replaced object.
    double variance; ///< Along-miss variance in square meters.
    pc::Plane plane; ///< Combined covariance and mean miss.
};
/// @brief Assign a rank-one contribution for one unknown marginal.
/// @param known Remaining covariance and mean in the common plane.
/// @param missing Identity of the missing object.
/// @return Prepared distribution or invalid model.
std::expected<Modification, Failure> replace(pc::Plane known, Object missing) noexcept {
    if (missing != Object::primary && missing != Object::secondary)
        return std::unexpected(Error::invalid);
    const Block fixed{known.xx_m2, known.xy_m2, known.yy_m2};
    if (!valid(fixed)) return std::unexpected(Error::covariance);
    const double q = distance(fixed, known.mean_m);
    if (!std::isfinite(q)) return std::unexpected(Error::numerical);
    const auto& m = known.mean_m;
    const double weight = q > 1 ? (q - 1) / q : 0.;
    const double xx = weight * m[0] * m[0], yy = weight * m[1] * m[1];
    if (!std::isfinite(xx + yy) || (weight > 0 && xx + yy == 0))
        return std::unexpected(Error::numerical);
    const pc::Plane plane{m, fixed.xx + xx, std::fma(weight * m[0], m[1], fixed.xy), fixed.yy + yy};
    return Modification{missing, xx + yy, plane};
}
/// @brief Choose the object whose removal leaves the greater squared distance.
/// @param p Two independent marginals in the same plane.
/// @return Modified distribution or both original marginals for small separation.
std::expected<Modification, Failure> replace(Pair p) noexcept {
    if (!valid(p.primary) || !valid(p.secondary)) return std::unexpected(Error::covariance);
    const double first = distance(p.secondary, p.mean_m), second = distance(p.primary, p.mean_m);
    if (!std::isfinite(first) || !std::isfinite(second)) return std::unexpected(Error::numerical);
    if (std::max(first, second) <= 1.)
        return Modification{Object::neither, 0., combined(p, Object::both, 1.)};
    const auto fixed = first >= second ? p.secondary : p.primary;
    return replace({p.mean_m, fixed.xx, fixed.xy, fixed.yy},
                   first >= second ? Object::primary : Object::secondary);
}
/// @brief Integrate a modified plane with a caller-selected estimator.
/// @tparam Result Result type providing the desired diagnostics.
/// @tparam Evaluate Callable accepting a projected plane.
/// @param model Replacement or prior error.
/// @param evaluate Numerical collision region integral.
/// @return Original error domain or result with replacement evidence.
template <class Result, class Evaluate>
std::expected<Result, Failure> integrate(const std::expected<Modification, Failure>& model,
                                         Evaluate evaluate) noexcept {
    if (!model) return error_of(model);
    const auto estimate = evaluate(model->plane);
    if (!estimate) return error_of(estimate);
    return Result{model->changed, model->variance, model->plane, *estimate};
}
} // namespace
std::expected<Correction, Failure> correlate(const encounter::Object& a, const encounter::Object& b,
                                             encounter::Limits limits, HardBodyRadius radius,
                                             Driver first, Driver second, double rho) noexcept {
    const double r = radius.meters;
    if (!(std::abs(rho) <= 1 && r > 0) || !std::isfinite(r)) return std::unexpected(Error::invalid);
    const auto x = response(a, first), y = response(b, second);
    if (!x || !y) return std::unexpected(!x ? x.error() : y.error());
    encounter::CrossCovariance cross{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            auto& value = cross.primary_secondary_m2[i][j];
            value = rho * (*x)[i] * (*y)[j];
            if (!std::isfinite(value) || (value == 0 && rho != 0 && (*x)[i] != 0 && (*y)[j] != 0))
                return std::unexpected(Error::numerical);
        }
    auto raw = encounter::prepare(a, b, encounter::Independent{}, limits);
    auto adjusted =
        encounter::detail::prepare_density(a, b, limits, {first.sigma, first.sensitivity_m},
                                           {second.sigma, second.sensitivity_m}, rho);
    if (!raw || !adjusted) return std::unexpected(!raw ? raw.error() : adjusted.error());
    return Correction{first,
                      second,
                      rho,
                      cross,
                      {*raw, pc::disk(raw->plane, radius)},
                      {*adjusted, pc::disk(adjusted->plane, radius)}};
}
std::expected<Matrix6, Failure> cross_covariance(const Matrix6& primary, const Matrix6& secondary,
                                                 StateDriver first, StateDriver second,
                                                 double rho) noexcept {
    if (!(std::abs(rho) <= 1.)) return std::unexpected(Error::invalid);
    auto x = displacement(primary, first), y = displacement(secondary, second);
    if (!x || !y) return std::unexpected(!x ? x.error() : y.error());
    Matrix6 cross{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j) {
            auto& v = cross[i][j];
            v = ((*x)[i] * (*y)[j]) * rho;
            if (!std::isfinite(v) || (v == 0. && rho != 0. && (*x)[i] != 0 && (*y)[j] != 0))
                return std::unexpected(Error::numerical);
        }
    return cross;
}
namespace {
/// @brief Validate the delivered joint covariance and form the relative distribution.
/// @param primary Primary state distribution.
/// @param secondary Secondary state distribution.
/// @param x Inertial cross block in primary-row order.
/// @param density Unrounded cross block when the original density responses are available.
/// @return Validated Gaussian of the relative Cartesian state.
std::expected<rates::Gaussian, Failure>
combine(const rates::Gaussian& primary, const rates::Gaussian& secondary, const Matrix6& x,
        const numerics::Matrix<6>* density = nullptr) noexcept {
    auto a = pack(primary), b = pack(secondary);
    std::array<std::array<double, 12>, 12> joint{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j) {
            joint[i][j] = a[i][j];
            joint[i + 6][j + 6] = b[i][j];
            joint[i][j + 6] = joint[j + 6][i] = x[i][j];
        }
    if (!semidefinite(joint)) return std::unexpected(Error::covariance);
    using numerics::Wide;
    Matrix6 combined{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j <= i; ++j) {
            const Wide forward = density ? (*density)[i][j] : Wide{x[i][j]};
            const Wide reverse = density ? (*density)[j][i] : Wide{x[j][i]};
            const auto v = (Wide{a[i][j]} - forward) + (Wide{b[i][j]} - reverse);
            if (!std::isfinite(v.hi)) return std::unexpected(Error::numerical);
            combined[i][j] = combined[j][i] = v.hi;
        }
    rates::Gaussian out{};
    for (unsigned i = 0; i < 3; ++i) {
        out.mean.position_m[i] = secondary.mean.position_m[i] - primary.mean.position_m[i];
        out.mean.velocity_mps[i] = secondary.mean.velocity_mps[i] - primary.mean.velocity_mps[i];
        for (unsigned j = 0; j < 3; ++j) {
            out.position_m2[i][j] = combined[i][j];
            out.velocity_position_m2ps[i][j] = combined[i + 3][j];
            out.velocity_m2ps2[i][j] = combined[i + 3][j + 3];
        }
    }
    if (auto check = rates::condition(out); !check) return error_of(check);
    return out;
}
} // namespace

std::expected<rates::Gaussian, Failure> relative(const rates::Gaussian& primary,
                                                 const rates::Gaussian& secondary,
                                                 const Dependence& model) noexcept {
    if (std::holds_alternative<std::monostate>(model))
        return std::unexpected(encounter::Error::missing_dependence);
    const auto* supplied = std::get_if<Matrix6>(&model);
    return combine(primary, secondary, supplied ? *supplied : Matrix6{});
}

std::expected<DensityStudy, Failure> dcp(const State& a, const State& b, encounter::Limits limits,
                                         HardBodyRadius radius, StateDriver first,
                                         StateDriver second, double rho) noexcept {
    const double r = radius.meters;
    if (!(r > 0 && std::isfinite(r))) return std::unexpected(Error::invalid);
    const auto cross =
        cross_covariance(pack(a.distribution), pack(b.distribution), first, second, rho);
    if (!cross) return error_of(cross);
    auto baseline = relative(a.distribution, b.distribution, encounter::Independent{});
    using numerics::Wide;
    numerics::Matrix<6> density{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            density[i][j] = (Wide{first.sigma} * first.sensitivity[i]) *
                            (Wide{second.sigma} * second.sensitivity[j]) * rho;
    auto adjusted = combine(a.distribution, b.distribution, *cross, &density);
    if (!baseline || !adjusted)
        return std::unexpected(!baseline ? baseline.error() : adjusted.error());
    auto raw = encounter::prepare(position(a), position(b), encounter::Independent{}, limits);
    auto corrected = encounter::detail::prepare_density(
        position(a), position(b), limits,
        {first.sigma, {first.sensitivity[0], first.sensitivity[1], first.sensitivity[2]}},
        {second.sigma, {second.sensitivity[0], second.sensitivity[1], second.sensitivity[2]}}, rho);
    if (!raw || !corrected) return std::unexpected(!raw ? raw.error() : corrected.error());
    return DensityStudy{first,
                        second,
                        rho,
                        *cross,
                        *baseline,
                        *adjusted,
                        {*raw, pc::disk(raw->plane, radius)},
                        {*corrected, pc::disk(corrected->plane, radius)}};
}
std::expected<Replacement, Failure> frisbee(Pair pair, HardBodyRadius radius) noexcept {
    return integrate<Replacement>(replace(pair),
                                  [&](pc::Plane plane) { return pc::disk(plane, radius); });
}
std::expected<RegionReplacement, Failure> frisbee(Pair pair, HardBodyRadius radius,
                                                  pc::FosterOptions options) noexcept {
    return integrate<RegionReplacement>(
        replace(pair), [&](pc::Plane plane) { return pc::foster(plane, radius, options); });
}
std::expected<Pair, Failure> project(const encounter::Object& a, const encounter::Object& b,
                                     encounter::Limits limits) noexcept {
    const auto prepared = encounter::prepare(a, b, encounter::Independent{}, limits);
    if (!prepared) return error_of(prepared);
    const auto first = encounter::inertial_covariance(a),
               second = encounter::inertial_covariance(b);
    if (!first || !second) return std::unexpected(!first ? first.error() : second.error());
    const Pair pair{prepared->plane.mean_m, projected(*first, *prepared),
                    projected(*second, *prepared)};
    if (!valid(pair.primary) || !valid(pair.secondary)) return std::unexpected(Error::covariance);
    return pair;
}
std::expected<pc::Plane, Failure> project(encounter::Object known, const CartesianState& other,
                                          encounter::Limits limits) noexcept {
    // Reuse the compensated two-object projection. Two equal independent
    // blocks produce exactly twice the projected marginal in the same axes.
    auto first = encounter::inertial_covariance(known);
    if (!first) return error_of(first);
    known.covariance_m2 = *first;
    known.basis = encounter::Basis::inertial;
    auto duplicate = known;
    duplicate.state = other;
    auto projection = encounter::prepare(known, duplicate, encounter::Independent{}, limits);
    if (!projection) return error_of(projection);
    auto plane = projection->plane;
    plane.xx_m2 *= .5;
    plane.xy_m2 *= .5;
    plane.yy_m2 *= .5;
    if (!valid({plane.xx_m2, plane.xy_m2, plane.yy_m2})) return std::unexpected(Error::numerical);
    return plane;
}
std::expected<Replacement, Failure> frisbee(pc::Plane known, HardBodyRadius radius,
                                            Object missing) noexcept {
    return integrate<Replacement>(replace(known, missing),
                                  [&](pc::Plane plane) { return pc::disk(plane, radius); });
}
std::expected<RegionReplacement, Failure> frisbee(pc::Plane known, HardBodyRadius radius,
                                                  Object missing,
                                                  pc::FosterOptions options) noexcept {
    return integrate<RegionReplacement>(replace(known, missing), [&](pc::Plane plane) {
        return pc::foster(plane, radius, options);
    });
}
std::expected<Dilution, Failure> dilution(Pair pair, HardBodyRadius radius,
                                          DilutionOptions options) {
    const double r = radius.meters;
    if (!(r > 0 && std::isfinite(r) && std::isfinite(std::hypot(pair.mean_m[0], pair.mean_m[1])) &&
          options.scales >= Scaling::common && options.scales <= Scaling::separate &&
          options.tolerance > 0 && options.tolerance < 1 && options.threshold >= 0 &&
          options.threshold < 1 && options.budget >= 3 && options.budget <= 4096))
        return std::unexpected(Error::invalid);
    if ((!valid(pair.primary) && !zero(pair.primary)) ||
        (!valid(pair.secondary) && !zero(pair.secondary)) ||
        (zero(pair.primary) && zero(pair.secondary)))
        return std::unexpected(Error::covariance);
    auto nominal = sample(pair, r, Object::both, 1.);
    if (!nominal) return error_of(nominal);
    Dilution result{nominal->probability};
    unsigned flags = 0;
    double peak = nominal->probability;
    bool converged = true;
    for (auto change : {Object::both, Object::primary, Object::secondary}) {
        if (change == Object::both && options.scales != Scaling::common) continue;
        if (change == Object::primary && options.scales != Scaling::primary &&
            options.scales != Scaling::separate)
            continue;
        if (change == Object::secondary && options.scales != Scaling::secondary &&
            options.scales != Scaling::separate)
            continue;
        auto q = profile(pair, r, change, options, *nominal);
        if (!q) return error_of(q);
        converged = converged && q->converged;
        if (q->diluted) {
            flags += change == Object::both ? 11 : change == Object::primary ? 10 : 1;
            peak = std::max(peak, q->trials[q->peak].probability);
        }
        result.profiles.push_back(std::move(*q));
    }
    if (converged) {
        result.flags = flags;
        result.maximum_pc = peak;
    }
    return result;
}
std::expected<Maximum, Failure> maximum(Pair p, HardBodyRadius radius, Search s) {
    if (!valid(p.primary) || !valid(p.secondary)) return std::unexpected(Error::covariance);
    if (!(s.minimum > 0 && s.minimum <= 1 && s.maximum >= 1 && s.minimum < s.maximum &&
          std::isnormal(s.minimum * s.minimum) && std::isfinite(s.maximum * s.maximum) &&
          s.tolerance > 0 && std::isfinite(s.tolerance) && s.budget >= 17 && s.budget <= 4096 &&
          s.change >= Object::primary && s.change <= Object::both))
        return std::unexpected(Error::invalid);
    const auto nominal = pc::disk(combined(p, s.change, 1), radius);
    if (!nominal) return error_of(nominal);
    Maximum out{*nominal, {{1, *nominal}}};
    out.trials.reserve(s.budget);
    bool failure = false;
    auto probe = [&](double f) {
        const auto representable = [variance = f * f](Block b) {
            return std::isnormal(b.xx * variance) && std::isnormal(b.yy * variance) &&
                   (b.xy == 0 || std::isnormal(b.xy * variance));
        };
        const bool valid_scale = (s.change == Object::secondary || representable(p.primary)) &&
                                 (s.change == Object::primary || representable(p.secondary));
        std::expected<pc::Estimate, pc::Error> q = std::unexpected(pc::Error::numerical_range);
        if (valid_scale) q = pc::disk(combined(p, s.change, f), radius);
        out.trials.push_back({f, q});
        if (!q) {
            failure = true;
            return -1.;
        }
        if (q->probability > out.trials[out.peak].estimate->probability)
            out.peak = out.trials.size() - 1;
        return q->probability;
    };
    const auto lo = std::log(s.minimum), hi = std::log(s.maximum);
    const double step = (hi - lo) / 15;
    for (unsigned i = 0; i < 16; ++i)
        probe(!i ? s.minimum : i == 15 ? s.maximum : std::exp(lo + step * i));
    const auto best = std::log(out.trials[out.peak].sigma_factor);
    double left = std::max(lo, best - step), right = std::min(hi, best + step);
    while (!failure && right - left > s.tolerance && out.trials.size() + 2 <= s.budget) {
        const double u = std::lerp(left, right, 1. / 3), v = std::lerp(left, right, 2. / 3);
        if (u <= left || v >= right || u >= v) break;
        const double a = probe(std::exp(u)), b = probe(std::exp(v));
        if (a < b)
            left = u;
        else
            right = v;
    }
    out.converged = !failure && right - left <= s.tolerance;
    const auto& winner = out.trials[out.peak];
    out.diluted = out.converged && winner.sigma_factor < 1 &&
                  winner.estimate->probability > nominal->probability * (1 + 1e-12);
    return out;
}
} // namespace conjkit::uncertainty
