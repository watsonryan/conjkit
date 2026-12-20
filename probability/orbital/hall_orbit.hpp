/**
 * @file hall_orbit.hpp
 * @brief Elliptic equinoctial maps and implicit Kepler derivatives in SI units.
 * @author Watson
 */
#pragma once
#include <conjkit/hall.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

/// @brief Private orbital differential geometry shared by the Hall estimators.
namespace conjkit::hall::detail {
/// @brief Refine the peak for an independent ephemeris pair with CARA position metrics.
/// @param encounter Two inertial estimates with zero cross covariance.
/// @param primary_root Square root of the primary covariance after transport.
/// @param secondary_root Square root of the secondary covariance after transport.
/// @param max_iterations Maximum number of linearizations at the common epoch.
/// @param[in,out] diagnostics Per-object eigenvalue decisions at each iteration.
/// @return Original relative covariance at the refined point, before the separate rate floor.
[[nodiscard]] std::expected<Overlap, Error>
ephemeris_overlap(const Encounter& encounter, const Matrix6& primary_root,
                  const Matrix6& secondary_root, unsigned max_iterations,
                  rates::Remediation& diagnostics) noexcept;
/// @brief Cartesian or equinoctial six-vector.
using Vector6 = std::array<double, 6>;
/// @brief Full turn in radians.
inline constexpr double turn = 2 * std::numbers::pi;

/// @brief Scalar product of two three-vectors.
/// @param a First vector.
/// @param b Second vector.
/// @return Scalar product.
inline double dot(Vec3 a, Vec3 b) noexcept {
    return std::fma(a[0], b[0], std::fma(a[1], b[1], a[2] * b[2]));
}
/// @brief Three-dimensional cross product.
/// @param a First vector.
/// @param b Second vector.
/// @return Right-handed product.
inline Vec3 cross(Vec3 a, Vec3 b) noexcept {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
/// @brief Euclidean length of a three-vector.
/// @param a Input vector.
/// @return Nonnegative Euclidean norm.
inline double norm(Vec3 a) noexcept {
    return std::hypot(a[0], a[1], a[2]);
}
/// @brief Product of a vector and a scalar.
/// @param v Input vector.
/// @param s Scalar multiplier.
/// @return Scaled vector.
inline Vec3 scale(Vec3 v, double s) noexcept {
    for (auto& x : v)
        x *= s;
    return v;
}
/// @brief Three-vector difference.
/// @param a Minuend.
/// @param b Subtrahend.
/// @return Componentwise difference.
inline Vec3 minus(Vec3 a, Vec3 b) noexcept {
    for (int i = 0; i < 3; ++i)
        a[i] -= b[i];
    return a;
}
/// @brief Apply a three-dimensional linear map.
/// @param a Matrix in row-major order.
/// @param v Input vector.
/// @return Matrix-vector product.
inline Vec3 map(const Covariance3& a, Vec3 v) noexcept {
    return {dot(a[0], v), dot(a[1], v), dot(a[2], v)};
}

/// @brief Scalar with derivatives in all six epoch elements.
struct Dual {
    double x{};   ///< Value.
    Vector6 dx{}; ///< Gradient with respect to mean motion, two eccentricity components, two tilt
                  ///< coordinates and mean longitude.
    /// @brief Lift a scalar constant.
    /// @param v Constant field value.
    Dual(double v = 0.) : x(v) {}
};
/// @brief Componentwise differential addition.
/// @param a First term.
/// @param b Second term.
/// @return Sum with derivatives.
inline Dual operator+(Dual a, const Dual& b) noexcept {
    a.x += b.x;
    for (int i = 0; i < 6; ++i)
        a.dx[i] += b.dx[i];
    return a;
}
/// @brief Componentwise differential subtraction.
/// @param a First term.
/// @param b Second term.
/// @return Difference with derivatives.
inline Dual operator-(Dual a, const Dual& b) noexcept {
    a.x -= b.x;
    for (int i = 0; i < 6; ++i)
        a.dx[i] -= b.dx[i];
    return a;
}
/// @brief Product rule for two scalar fields.
/// @param a First factor.
/// @param b Second factor.
/// @return Product with derivatives.
inline Dual operator*(Dual a, const Dual& b) noexcept {
    for (int i = 0; i < 6; ++i)
        a.dx[i] = a.dx[i] * b.x + a.x * b.dx[i];
    a.x *= b.x;
    return a;
}
/// @brief Quotient rule for two scalar fields with nonzero denominator.
/// @param a Numerator.
/// @param b Denominator.
/// @return Quotient with derivatives.
inline Dual operator/(Dual a, const Dual& b) noexcept {
    a.x /= b.x;
    for (int i = 0; i < 6; ++i)
        a.dx[i] = (a.dx[i] - a.x * b.dx[i]) / b.x;
    return a;
}
/// @brief Apply one scalar derivative to a gradient.
/// @param a Original field.
/// @param value Transformed value.
/// @param derivative Derivative with respect to the original field.
/// @return Transformed field with derivatives.
inline Dual chain(Dual a, double value, double derivative) noexcept {
    a.x = value;
    for (auto& d : a.dx)
        d *= derivative;
    return a;
}

/// @brief Mean motion, eccentricity, tilt and epoch longitude on a chosen equinoctial chart.
struct Elements {
    Vector6 values{}; ///< n in rad/s, af, ag, chi, psi, and L in radians.
    int pole{1};      ///< Positive for the prograde chart or negative for the retrograde chart.
};

/// @brief Rotate the reference axes through pi about the first axis if the south pole is used.
/// @param v Original components.
/// @param pole Selected pole sign.
/// @return Components in the selected chart.
inline Vec3 orient(Vec3 v, int pole) noexcept {
    return {v[0], pole * v[1], pole * v[2]};
}

/// @brief Recover nonsingular elements from one bound, nonradial orbit.
/// @param state Cartesian state in SI units.
/// @param mu Gravitational parameter in cubic meters per square second.
/// @param chart Pole chart override, zero selects the nearer pole.
/// @return Equinoctial elements or a domain error.
inline std::expected<Elements, Error> elements(CartesianState state, double mu,
                                               int chart = 0) noexcept {
    Vec3 r = state.position_m, v = state.velocity_mps;
    if (!std::isfinite(norm(r)) || !std::isfinite(norm(v)) || !std::isfinite(mu) || mu <= 0)
        return std::unexpected(Error::invalid_input);
    if (chart < -1 || chart > 1) return std::unexpected(Error::invalid_input);
    const int pole = chart ? chart : (cross(r, v)[2] < 0 ? -1 : 1);
    r = orient(r, pole);
    v = orient(v, pole);
    const Vec3 h = cross(r, v);
    const double length = norm(r), momentum = norm(h);
    const double a = 1. / (2. / length - dot(v, v) / mu);
    if (!(a > 0) || !std::isfinite(a) || !(momentum > 0)) return std::unexpected(Error::orbit);
    const double x = h[0] / (momentum + h[2]), y = -h[1] / (momentum + h[2]);
    const double s = 2. / (1 + x * x + y * y);
    const Vec3 u{1 - s * x * x, s * x * y, -s * x}, w{s * x * y, 1 - s * y * y, s * y};
    const auto e = minus(scale(cross(v, h), 1. / mu), scale(r, 1. / length));
    const double f = dot(e, u), g = dot(e, w), q = std::sqrt(1 - f * f - g * g);
    if (!(q > 0)) return std::unexpected(Error::orbit);
    const double X = dot(r, u) / a + f, Y = dot(r, w) / a + g;
    const double k = (g * X - f * Y) / (q * (1 + q));
    const double c = X + g * k, d = Y - f * k;
    const double n = std::sqrt(mu / a) / a;
    if (!(n > 0) || !std::isfinite(turn / n)) return std::unexpected(Error::orbit);
    return Elements{{n, f, g, x, y, std::atan2(d, c) - f * d + g * c}, pole};
}

/// @brief Choose the same equinoctial chart for all orbital study stages.
/// @param state Inertial Cartesian state in SI units.
/// @param mu Gravitational parameter in cubic meters per square second.
/// @return Mean elements in the north chart unless near its retrograde singularity.
inline std::expected<Elements, Error> orbit_elements(CartesianState state, double mu) noexcept {
    const auto nearest = elements(state, mu);
    if (!nearest) return std::unexpected(nearest.error());
    if (nearest->pole < 0 && std::hypot(nearest->values[3], nearest->values[4]) > .001)
        return elements(state, mu, 1);
    return nearest;
}

/// @brief Cartesian state and partial derivatives with respect to epoch elements.
struct Mapped {
    Vector6 state{};    ///< Position and velocity in the original frame.
    Matrix6 jacobian{}; ///< State derivatives, one element per column.
};

/// @brief Solve the elliptic Kepler equation, then differentiate implicitly.
/// @param orbit Elements at the common epoch.
/// @param time_s Time from the epoch in seconds.
/// @param mu Gravitational parameter in cubic meters per square second.
/// @return Inertial state and its Jacobian or a domain error.
inline std::expected<Mapped, Error> cartesian(const Elements& orbit, double time_s,
                                              double mu) noexcept {
    std::array<Dual, 6> z{};
    for (int i = 0; i < 6; ++i) {
        z[i].x = orbit.values[i];
        z[i].dx[i] = 1.;
    }
    const auto& [n, f, g, x, y, l] = z;
    const Dual q2 = 1. - f * f - g * g;
    if (!(n.x > 0) || !(q2.x > 0)) return std::unexpected(Error::orbit);
    const double q = std::sqrt(q2.x);
    const Dual beta = 1. / (1. + chain(q2, q, .5 / q));
    const double axis = std::cbrt(mu / n.x / n.x);
    const Dual a = chain(n, axis, -2. * axis / (3. * n.x));
    const Dual longitude = l + n * time_s;
    const double m = std::remainder(longitude.x, turn);
    double low = m - 1., high = m + 1., angle = m;
    double c{}, s{}, derivative{};
    for (unsigned iter = 0;; ++iter) {
        if (iter == 64) return std::unexpected(Error::orbit);
        c = std::cos(angle);
        s = std::sin(angle);
        const double residual = (angle - m) - f.x * s + g.x * c;
        derivative = 1. - f.x * c - g.x * s;
        const double delta = residual / derivative;
        if (std::abs(delta) < 4 * std::numeric_limits<double>::epsilon()) break;
        if (residual > 0)
            high = angle;
        else
            low = angle;
        const double next = angle - delta;
        angle = next > low && next < high ? next : (low + high) * .5;
    }
    const auto partial = longitude + f * s - g * c;
    const auto C = chain(partial, c, -s / derivative), S = chain(partial, s, c / derivative);
    const auto factor = a * n / (1. - f * C - g * S);
    const auto X = a * (C - f - beta * g * (g * C - f * S));
    const auto Y = a * (S - g + beta * f * (g * C - f * S));
    const auto U = factor * (beta * g * (g * S + f * C) - S);
    const auto V = factor * (C - beta * f * (g * S + f * C));
    const auto b = 2. / (1. + x * x + y * y);
    const std::array<Dual, 3> u{1. - b * x * x, b * x * y, 0. - b * x},
        w{b * x * y, 1. - b * y * y, b * y};
    Mapped result{};
    for (int i = 0; i < 6; ++i) {
        const int j = i % 3;
        const auto value =
            (j == 0 ? 1 : orbit.pole) * (i < 3 ? X * u[j] + Y * w[j] : U * u[j] + V * w[j]);
        if (!std::isfinite(value.x)) return std::unexpected(Error::orbit);
        result.state[i] = value.x;
        result.jacobian[i] = value.dx;
    }
    return result;
}

/// @brief Invert the epoch element-to-state Jacobian by pivoted elimination.
/// @param a Nonsingular matrix of Cartesian derivatives.
/// @return Map from Cartesian errors to element errors or a singularity.
inline std::expected<Matrix6, Error> inverse(Matrix6 a) noexcept {
    Matrix6 r{};
    for (int i = 0; i < 6; ++i)
        r[i][i] = 1;
    for (int i = 0; i < 6; ++i) {
        int k = i;
        for (int j = i + 1; j < 6; ++j)
            if (std::abs(a[j][i]) > std::abs(a[k][i])) k = j;
        std::swap(a[k], a[i]);
        std::swap(r[k], r[i]);
        const double pivot = a[i][i];
        if (!std::isfinite(pivot) || pivot == 0) return std::unexpected(Error::orbit);
        for (int j = 0; j < 6; ++j) {
            a[i][j] /= pivot;
            r[i][j] /= pivot;
        }
        for (int row = 0; row < 6; ++row)
            if (row != i) {
                const double v = a[row][i];
                for (int j = 0; j < 6; ++j) {
                    a[row][j] = std::fma(-v, a[i][j], a[row][j]);
                    r[row][j] = std::fma(-v, r[i][j], r[row][j]);
                }
            }
    }
    return r;
}

} // namespace conjkit::hall::detail
