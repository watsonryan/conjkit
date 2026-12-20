/**
 * @file encounter.cpp
 * @brief Prepare joint covariances and a deterministic encounter plane.
 * @author Watson
 */
#include <conjkit/encounter.hpp>
#include "encounter_density.hpp"
#include "../../core/frozen_rotation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace conjkit::encounter {
namespace {
using namespace detail;
/// @brief Normalized Cholesky pivot floor and RTN orthogonality tolerance for binary64.
constexpr double resolution = 64 * std::numeric_limits<double>::epsilon();

/// @brief Check that all three vector components are finite.
/// @param v Input components.
/// @return True if every component is finite.
bool finite(const Vec3& v) noexcept {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

/// @brief Compute the Euclidean norm using a scaled hypotenuse.
/// @param a Cartesian vector.
/// @return Length in the input units.
double norm(const Vec3& a) noexcept {
    // Fix the order of operations across standard libraries. Scaling by a
    // power of two preserves the significand and keeps the largest square
    // in [1,4). A rounded speed can change an inclusive eligibility check.
    const double largest = std::max({std::abs(a[0]), std::abs(a[1]), std::abs(a[2])});
    if (largest == 0 || !std::isfinite(largest)) return largest;
    const int exponent = std::ilogb(largest);
    const double x = std::scalbn(a[0], -exponent);
    const double y = std::scalbn(a[1], -exponent);
    const double z = std::scalbn(a[2], -exponent);
    return std::scalbn(std::sqrt((x * x + y * y) + z * z), exponent);
}

/// @brief Normalize a vector by its previously checked positive magnitude.
/// @param v Vector to normalize.
/// @param length Positive norm of v.
/// @return Dimensionless direction.
Vec3 unit(Vec3 v, double length) noexcept {
    for (auto& component : v)
        component /= length;
    return v;
}

/// @brief Subtract corresponding Cartesian components.
/// @param a First vector.
/// @param b Second vector in the same basis.
/// @return First vector minus the second.
Vec3 difference(const Vec3& a, const Vec3& b) noexcept {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

/// @brief Return the scalar product in the common basis.
/// @param a First vector.
/// @param b Second vector in the same basis.
/// @return Sum of pairwise component products.
double dot(const Vec3& a, const Vec3& b) noexcept {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/// @brief Test an N-dimensional covariance by Cholesky after rescaling to unit variances.
/// @tparam N Number of coordinates.
/// @param c Covariance to validate.
/// @param invalid Error identifying the block if symmetry or positive definiteness fails.
/// @param semidefinite Permit exact zero pivots with zero corresponding residuals.
/// @return Success for resolved positive pivots, or a covariance or numerical error.
template <std::size_t N>
std::expected<void, Error> check_covariance(const std::array<std::array<double, N>, N>& c,
                                            Error invalid, bool semidefinite = false) noexcept {
    std::array<double, N> sigma{};
    std::array<std::array<double, N>, N> l{};
    for (std::size_t i = 0; i < N; ++i) {
        if (semidefinite && c[i][i] == 0.) {
            for (std::size_t j = 0; j < N; ++j)
                if (c[i][j] != 0. || c[j][i] != 0.) return std::unexpected(invalid);
            continue;
        }
        if (!(c[i][i] > 0) || !std::isfinite(c[i][i])) return std::unexpected(invalid);
        // A subnormal variance loses significant bits when projected row
        // products round independently. Reject it even for diagonal input.
        if (!std::isnormal(c[i][i])) return std::unexpected(Error::numerical_range);
        sigma[i] = std::sqrt(c[i][i]);
        for (std::size_t j = 0; j <= i; ++j) {
            if (sigma[j] == 0.) continue;
            if (c[i][j] != c[j][i]) return std::unexpected(invalid);
            double value = c[i][j] / sigma[i] / sigma[j];
            if (!std::isfinite(value)) return std::unexpected(invalid);
            if (c[i][j] != 0 && value == 0) return std::unexpected(Error::numerical_range);
            for (std::size_t k = 0; k < j; ++k)
                value -= l[i][k] * l[j][k];
            if (i == j) {
                if (semidefinite && value == 0.) continue;
                if (!(value > resolution)) return std::unexpected(invalid);
                l[i][j] = std::sqrt(value);
            } else if (l[j][j] == 0.) {
                if (value != 0.) return std::unexpected(invalid);
            } else {
                l[i][j] = value / l[j][j];
            }
        }
    }
    return {};
}

/// @brief Convert three binary64 values to compensated components.
/// @param x Input direction, position or velocity.
/// @return Three exact input components.
Row<3> expand(const Vec3& x) noexcept {
    return {x[0], x[1], x[2]};
}

/// @brief Scale a compensated vector by an exact power of two to bound its squared length.
/// @param[in,out] v State difference. The largest nonzero component becomes order one.
/// @return Exponent removed from the vector or an error if a component was lost.
std::expected<int, Error> rescale(Row<3>& v) noexcept {
    const double largest = std::max({std::abs(v[0].hi), std::abs(v[1].hi), std::abs(v[2].hi)});
    if (largest == 0) return 0;
    const int exponent = std::ilogb(largest);
    for (auto& value : v) {
        const Wide scaled{std::scalbn(value.hi, -exponent), std::scalbn(value.lo, -exponent)};
        if (std::scalbn(scaled.hi, exponent) != value.hi ||
            std::scalbn(scaled.lo, exponent) != value.lo)
            return std::unexpected(Error::numerical_range);
        value = scaled;
    }
    return exponent;
}

/// @brief Round a vector once, at the public boundary.
/// @param x Compensated vector.
/// @return Leading binary64 components.
Vec3 narrow(const Row<3>& x) noexcept {
    return {x[0].hi, x[1].hi, x[2].hi};
}

/// @brief Compute a rotation using the unrounded nominal RTN directions.
/// @param body Common-epoch state with a symmetric position covariance.
/// @param semidefinite Accept exact zero pivots before projected covariance conditioning.
/// @return Symmetric inertial covariance preserving the rotation residuals or a domain fault.
std::expected<Matrix<3>, Error> inertial(const Object& body, bool semidefinite = false) noexcept {
    const auto& [r, v] = body.state;
    if (body.frame != Frame::eme2000 && body.frame != Frame::gcrf)
        return std::unexpected(Error::frame_mismatch);
    if (!finite(r) || !finite(v)) return std::unexpected(Error::invalid_state);
    const auto& c = body.covariance_m2;
    const auto valid = check_covariance(c, Error::bad_covariance, semidefinite);
    if (!valid) return std::unexpected(valid.error());
    Matrix<3> block{expand(c[0]), expand(c[1]), expand(c[2])};
    if (body.basis == Basis::inertial) return block;
    if (body.basis != Basis::rtn) return std::unexpected(Error::bad_covariance);

    const auto rotation = rtn_rotation(body.state);
    if (!rotation) return std::unexpected(rotation.error());
    const auto out = frozen_covariance<Wide>(c, *rotation);
    if (!out) return std::unexpected(Error::numerical_range);
    return *out;
}
} // namespace

std::expected<detail::Matrix<3>, Error> detail::rtn_rotation(const CartesianState& state) noexcept {
    const auto& [r, v] = state;
    if (!finite(r) || !finite(v)) return std::unexpected(Error::invalid_state);
    const double radius = norm(r), speed = norm(v);
    if (!(radius > 0 && speed > 0) || !std::isfinite(radius) || !std::isfinite(speed))
        return std::unexpected(Error::undefined_rtn);
    const auto radial = unit(r, radius);
    const auto velocity = unit(v, speed);
    if (!(std::abs(dot(radial, radial) - 1.) <= resolution) ||
        !(std::abs(dot(velocity, velocity) - 1.) <= resolution))
        return std::unexpected(Error::undefined_rtn);
    // The orbit normal loses resolution as the angle approaches zero or pi.
    const auto rotation =
        frozen_rotation(r, v, FrozenFrame::rsw, std::numeric_limits<double>::epsilon());
    if (!rotation) return std::unexpected(Error::undefined_rtn);
    return *rotation;
}

namespace {
/// @brief Three relative position errors driven by six independent unit variates.
using DifferenceFactor = std::array<Row<6>, 3>;

/// @brief Factor the joint covariance and difference its two position blocks.
/// @param a Compensated primary marginal.
/// @param b Compensated secondary marginal.
/// @param paired Inertial cross block, or null for independent errors.
/// @param semidefinite Preserve zero directions for methods that condition the projection.
/// @return Relative position factor in meters, or an invalid model or conditioning error.
std::expected<DifferenceFactor, Error> factor(const Matrix<3>& a, const Matrix<3>& b,
                                              const Matrix<3>* paired, bool semidefinite) noexcept {
    const Error invalid = paired ? Error::bad_joint_covariance : Error::numerical_range;
    Matrix<6> c{}, l{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            c[i][j] = a[i][j];
            c[i + 3][j + 3] = b[i][j];
            if (paired) c[j + 3][i] = (*paired)[i][j];
        }
    Row<6> sigma{};
    for (unsigned i = 0; i < 6; ++i) {
        if (semidefinite && c[i][i].hi == 0. && c[i][i].lo == 0.) {
            for (unsigned j = 0; j < 6; ++j) {
                const auto value = c[std::max(i, j)][std::min(i, j)];
                if (value.hi != 0. || value.lo != 0.) return std::unexpected(invalid);
            }
            continue;
        }
        if (!(c[i][i].hi > 0)) return std::unexpected(invalid);
        if (!std::isnormal(c[i][i].hi)) return std::unexpected(Error::numerical_range);
        sigma[i] = root(c[i][i]);
        for (unsigned j = 0; j <= i; ++j) {
            if (sigma[j].hi == 0.) continue;
            Wide value = c[i][j] / sigma[i] / sigma[j];
            if (!std::isfinite(value.hi)) return std::unexpected(invalid);
            if (value.hi == 0 && c[i][j].hi != 0) return std::unexpected(Error::numerical_range);
            for (unsigned k = 0; k < j; ++k)
                value = value - l[i][k] * l[j][k];
            if (i == j) {
                if (semidefinite && value.hi == 0. && value.lo == 0.) continue;
                if (!(value.hi > resolution)) return std::unexpected(invalid);
                l[i][i] = root(value);
            } else if (l[j][j].hi == 0.) {
                if (value.hi != 0. || value.lo != 0.) return std::unexpected(invalid);
            } else
                l[i][j] = value / l[j][j];
        }
    }
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j <= i; ++j)
            l[i][j] = l[i][j] * sigma[i];
    // Retain the original full-space range and conditioning check, even if
    // the rejected direction would subsequently disappear in projection.
    DifferenceFactor relative{};
    Covariance3 check{};
    for (unsigned i = 0; i < 3; ++i) {
        for (unsigned k = 0; k < 6; ++k)
            relative[i][k] = l[i + 3][k] - l[i][k];
        for (unsigned j = 0; j <= i; ++j)
            check[i][j] = check[j][i] = inner(relative[i], relative[j]).hi;
    }
    if (!check_covariance(check, Error::numerical_range, semidefinite))
        return std::unexpected(Error::numerical_range);
    return relative;
}

/// @brief Project the relative factor on one physical direction.
/// @param l Relative position factor.
/// @param axis Common inertial projection direction.
/// @return A row in the six-dimensional independent noise space.
Row<6> project_factor(const DifferenceFactor& l, const Row<3>& axis) noexcept {
    Row<6> row{};
    for (unsigned k = 0; k < 6; ++k)
        for (unsigned i = 0; i < 3; ++i)
            row[k] = row[k] + axis[i] * l[i][k];
    return row;
}

/// @brief Diagonalize a two-row factor by a Jacobi rotation and align the inertial axes.
/// @param[in,out] x First direction perpendicular to the relative velocity.
/// @param[in,out] y Second direction with x cross y parallel to the velocity.
/// @param[in,out] first Factor row of the first coordinate.
/// @param[in,out] second Factor row of the second coordinate.
/// @return True on success. A finite unresolved eigengap retains the original basis.
bool align(Row<3>& x, Row<3>& y, Row<6>& first, Row<6>& second) noexcept {
    const auto xx = inner(first, first), yy = inner(second, second), xy = inner(first, second);
    const double scale = std::max(xx.hi, yy.hi);
    if (!(xx.hi >= 0 && yy.hi >= 0 && std::isfinite(scale) && std::isfinite(xy.hi))) return false;
    if (xy.hi == 0) return true;
    const auto d = (xx - yy) / scale, twice = (xy / scale) * 2.;
    if (std::max(std::abs(d.hi), std::abs(twice.hi)) <= resolution) return true;
    // Use the root with |tan(theta)| <= 1, without subtracting close eigenvalues.
    const auto gap = root(d * d + twice * twice);
    const auto tangent = twice / (d + (d.hi < 0 ? -gap : gap));
    const auto cosine = Wide{1.} / root(Wide{1.} + tangent * tangent);
    const auto sine = tangent * cosine;
    rotate(first, second, cosine, sine);
    rotate(x, y, cosine, sine);
    return true;
}
} // namespace

std::expected<Covariance3, Error> inertial_covariance(const Object& body,
                                                      bool allow_semidefinite) noexcept {
    const auto block = inertial(body, allow_semidefinite);
    if (!block) return std::unexpected(block.error());
    Covariance3 result{};
    for (unsigned i = 0; i < 3; ++i)
        result[i] = narrow((*block)[i]);
    if (!check_covariance(result, Error::numerical_range, allow_semidefinite))
        return std::unexpected(Error::numerical_range);
    return result;
}

namespace {
/// @brief Apply the common joint validation and projection to the original marginal inputs.
/// @param a Primary state and covariance.
/// @param b Secondary state and covariance.
/// @param paired Inertial cross block, or null for independent errors.
/// @param limits Linear encounter limits.
/// @return Projected geometry or a typed failure.
std::expected<Prepared, Error> prepare_joint(const Object& a, const Object& b,
                                             const Matrix<3>* paired, Limits limits) noexcept {
    if (!(limits.min_speed_mps > 0 && limits.max_abs_offset_s >= 0) ||
        !std::isfinite(limits.min_speed_mps) || !std::isfinite(limits.max_abs_offset_s))
        return std::unexpected(Error::invalid_limits);
    if (a.frame != b.frame) return std::unexpected(Error::frame_mismatch);
    if (a.epoch != b.epoch) return std::unexpected(Error::epoch_mismatch);
    const auto ca = inertial(a, limits.allow_semidefinite),
               cb = inertial(b, limits.allow_semidefinite);
    if (!ca) return std::unexpected(ca.error());
    if (!cb) return std::unexpected(cb.error());
    const auto c = factor(*ca, *cb, paired, limits.allow_semidefinite);
    if (!c) return std::unexpected(c.error());
    const auto r = difference(b.state.position_m, a.state.position_m);
    const auto v = difference(b.state.velocity_mps, a.state.velocity_mps);
    const double speed = norm(v);
    if (!std::isfinite(speed) || !finite(r)) return std::unexpected(Error::numerical_range);
    if (speed < limits.min_speed_mps) return std::unexpected(Error::slow_encounter);
    const auto u = unit(v, speed);
    if (!(std::abs(dot(u, u) - 1.) <= resolution)) return std::unexpected(Error::numerical_range);
    Row<3> dr{}, dv{};
    for (unsigned i = 0; i < 3; ++i) {
        dr[i] = two_sum(b.state.position_m[i], -a.state.position_m[i]);
        dv[i] = two_sum(b.state.velocity_mps[i], -a.state.velocity_mps[i]);
    }
    // Evaluate the time correction before normalizing the velocity. Normalizing
    // first can turn an exactly perpendicular encounter into a nonzero offset.
    const auto er = rescale(dr), ev = rescale(dv);
    if (!er || !ev) return std::unexpected(Error::numerical_range);
    const auto correction = -inner(dr, dv) / inner(dv, dv);
    const double dt = std::scalbn(correction.hi, *er - *ev);
    if (!std::isfinite(dt) || (dt == 0 && correction.hi != 0))
        return std::unexpected(Error::numerical_range);
    if (std::abs(dt) > limits.max_abs_offset_s) return std::unexpected(Error::outside_window);
    const auto w = normalized(dv);
    // Choose a stable seed even for a central encounter. Rotate the factor and axes
    // together before rounding either the mean or the projected variances.
    unsigned axis = 0;
    for (unsigned i = 1; i < 3; ++i)
        if (std::abs(w[i].hi) < std::abs(w[axis].hi)) axis = i;
    Row<3> seed{};
    seed[axis] = 1.;
    auto x = normalized(perpendicular(w, seed));
    auto y = perpendicular(w, x);
    auto first = project_factor(*c, x), second = project_factor(*c, y);
    if (!align(x, y, first, second)) return std::unexpected(Error::numerical_range);
    const pc::Plane plane{{std::scalbn(inner(dr, x).hi, *er), std::scalbn(inner(dr, y).hi, *er)},
                          inner(first, first).hi,
                          inner(first, second).hi,
                          inner(second, second).hi};
    const double miss = std::hypot(plane.mean_m[0], plane.mean_m[1]);
    const std::array<std::array<double, 2>, 2> projected{
        {{plane.xx_m2, plane.xy_m2}, {plane.xy_m2, plane.yy_m2}}};
    if (!std::isfinite(miss) ||
        !check_covariance(projected, Error::numerical_range, limits.allow_semidefinite))
        return std::unexpected(Error::numerical_range);
    return Prepared{plane, narrow(x), narrow(y), speed, dt, miss};
}

/// @brief Rotate a position sensitivity before applying its standard deviation.
/// @param state Nominal state defining the RTN axes.
/// @param response Density uncertainty and position sensitivity.
/// @param basis Axes of the sensitivity.
/// @return Inertial one-sigma displacement with rotation and product residuals.
std::expected<Row<3>, Error> displacement(const CartesianState& state, Response response,
                                          Basis basis) noexcept {
    auto value = expand(response.sensitivity_m);
    if (basis == Basis::rtn) {
        const auto rotation = rtn_rotation(state);
        if (!rotation) return std::unexpected(rotation.error());
        const auto original = value;
        for (unsigned i = 0; i < 3; ++i)
            value[i] = inner((*rotation)[i], original);
    } else if (basis != Basis::inertial)
        return std::unexpected(Error::bad_covariance);
    for (auto& x : value)
        x = x * response.sigma;
    return value;
}
} // namespace

std::expected<Prepared, Error> detail::prepare_density(const Object& a, const Object& b,
                                                       Limits limits, Response first,
                                                       Response second, double rho,
                                                       Basis basis) noexcept {
    const auto u = displacement(a.state, first, basis), v = displacement(b.state, second, basis);
    if (!u || !v) return std::unexpected(!u ? u.error() : v.error());
    Matrix<3> cross_block{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            cross_block[i][j] = ((*u)[i] * (*v)[j]) * rho;
    return prepare_joint(a, b, &cross_block, limits);
}

std::expected<Prepared, Error> prepare(const Object& a, const Object& b, const Dependence& model,
                                       Limits limits) noexcept {
    if (std::holds_alternative<Independent>(model)) return prepare_joint(a, b, nullptr, limits);
    const auto* paired = std::get_if<CrossCovariance>(&model);
    if (!paired) return std::unexpected(Error::missing_dependence);
    detail::Matrix<3> cross_block{};
    for (unsigned i = 0; i < 3; ++i)
        cross_block[i] = expand(paired->primary_secondary_m2[i]);
    return prepare_joint(a, b, &cross_block, limits);
}
} // namespace conjkit::encounter
