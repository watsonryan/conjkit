/**
 * @file rates.cpp
 * @brief Conditional Gaussian surface integration and time-resolved entry estimates.
 * @author Watson
 */
#include <conjkit/rates.hpp>
#include "hall_surface.hpp"
#include "orbital_metric.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace conjkit::rates {
namespace {
/// @brief Circular constant in binary64.
constexpr double pi = std::numbers::pi;
/// @brief Natural log of two pi.
const double log_tau = std::log(2 * pi);

/**
 * @brief Compute a Cartesian inner product.
 * @param x First vector.
 * @param y Second vector.
 * @return Scalar product.
 */
double dot(Vec3 x, Vec3 y) noexcept {
    return std::fma(x[0], y[0], std::fma(x[1], y[1], x[2] * y[2]));
}

/**
 * @brief Measure a vector without explicit squaring.
 * @param x Three components.
 * @return Euclidean length.
 */
double norm(Vec3 x) noexcept {
    return std::hypot(x[0], x[1], x[2]);
}

/**
 * @brief Check three components.
 * @param x Vector or matrix row.
 * @return True for finite values.
 */
bool finite(Vec3 x) noexcept {
    return std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2]);
}

/**
 * @brief Check a full matrix.
 * @param a Three rows.
 * @return True for finite values.
 */
bool finite(const Covariance3& a) noexcept {
    return finite(a[0]) && finite(a[1]) && finite(a[2]);
}

/**
 * @brief Compute x plus a scaled y.
 * @param x Constant vector.
 * @param scale Multiplier.
 * @param y Direction vector.
 * @return Linear combination.
 */
Vec3 add(Vec3 x, double scale, Vec3 y) noexcept {
    for (int i = 0; i < 3; ++i)
        x[i] = std::fma(scale, y[i], x[i]);
    return x;
}

/**
 * @brief Compute a cross product.
 * @param a First vector.
 * @param b Second vector.
 * @return Right-handed product.
 */
Vec3 cross(Vec3 a, Vec3 b) noexcept {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/**
 * @brief Transform a vector.
 * @param a Linear map.
 * @param x Input components.
 * @return Matrix-vector product.
 */
Vec3 apply_map(const Covariance3& a, Vec3 x) noexcept {
    return {dot(a[0], x), dot(a[1], x), dot(a[2], x)};
}

/**
 * @brief Transpose a matrix.
 * @param a Input rows.
 * @return Transposed matrix.
 */
Covariance3 transpose(Covariance3 a) noexcept {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < i; ++j)
            std::swap(a[i][j], a[j][i]);
    return a;
}

/**
 * @brief Multiply one map by another.
 * @param a Left matrix.
 * @param b Right matrix.
 * @return Matrix product.
 */
Covariance3 product(Covariance3 a, const Covariance3& b) noexcept {
    const auto columns = transpose(b);
    for (auto& row : a)
        row = apply_map(columns, row);
    return a;
}

/**
 * @brief Compute a matrix magnitude.
 * @param a Three matrix rows.
 * @return Frobenius norm.
 */
double magnitude(const Covariance3& a) noexcept {
    return std::hypot(norm(a[0]), norm(a[1]), norm(a[2]));
}

/**
 * @brief Compute a Cholesky factor without modifying a supplied covariance.
 * @param a Symmetric matrix.
 * @param semidefinite Accept an exact zero pivot with a zero trailing column.
 * @return Lower triangle or a covariance error.
 */
std::expected<Covariance3, Error> factor(const Covariance3& a, bool semidefinite) noexcept {
    if (!finite(a) || transpose(a) != a) return std::unexpected(Error::covariance);
    Covariance3 l{};
    const double largest = std::max({a[0][0], a[1][1], a[2][2]});
    for (int j = 0; j < 3; ++j) {
        for (int i = j; i < 3; ++i) {
            double d = a[i][j];
            for (int k = 0; k < j; ++k)
                d = std::fma(-l[i][k], l[j][k], d);
            if (!std::isfinite(d)) return std::unexpected(Error::covariance);
            if (i == j) {
                if (d == 0 && semidefinite) continue;
                if (!(d > 1e-12 * largest && d > 0)) return std::unexpected(Error::covariance);
                l[i][j] = std::sqrt(d);
            } else if (l[j][j] > 0)
                l[i][j] = d / l[j][j];
            else if (d != 0)
                return std::unexpected(Error::covariance);
        }
    }
    return l;
}

/**
 * @brief Invert an accepted lower triangular factor by forward substitution.
 * @param l Position covariance square root.
 * @return Map from position residuals to standardized coordinates.
 */
Covariance3 whitening(const Covariance3& l) noexcept {
    Covariance3 w{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j <= i; ++j) {
            double value = i == j ? 1. : 0.;
            for (int k = j; k < i; ++k)
                value = std::fma(-l[i][k], w[k][j], value);
            w[i][j] = value / l[i][i];
        }
    return w;
}

} // namespace

/// @brief Accumulate covariance and angular diagnostics across segments.
void Remediation::merge(const Remediation& other) noexcept {
    evaluations += other.evaluations;
    clipped += other.clipped;
    nonpositive_directions += other.nonpositive_directions;
    negative_directions += other.negative_directions;
    floor_m2 = std::max(floor_m2, other.floor_m2);
    precision_clipped += other.precision_clipped;
    precision_floor_per_m2 = std::max(precision_floor_per_m2, other.precision_floor_per_m2);
    if (other.minimum_eigenvalue_m2 &&
        (!minimum_eigenvalue_m2 || *other.minimum_eigenvalue_m2 < *minimum_eigenvalue_m2))
        minimum_eigenvalue_m2 = other.minimum_eigenvalue_m2;
}

/// @brief Convert a marginal velocity covariance into a conditional covariance.
std::expected<Flow, Error> condition(const Gaussian& state) noexcept {
    if (!finite(state.mean.position_m) || !finite(state.mean.velocity_mps))
        return std::unexpected(Error::invalid_input);
    auto l = factor(state.position_m2, false);
    if (!l || !finite(state.velocity_position_m2ps) || !finite(state.velocity_m2ps2) ||
        transpose(state.velocity_m2ps2) != state.velocity_m2ps2)
        return std::unexpected(Error::covariance);
    const auto u = product(state.velocity_position_m2ps, transpose(whitening(*l)));
    auto residual = state.velocity_m2ps2;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j <= i; ++j)
            residual[i][j] = residual[j][i] = state.velocity_m2ps2[i][j] - dot(u[i], u[j]);
    if (!factor(residual, true)) return std::unexpected(Error::covariance);
    return Flow{state.mean, state.position_m2, state.velocity_position_m2ps, residual};
}

namespace {
/// @brief Retain the principal directions of a narrow position distribution when whitening.
/// @param basis Orthonormal eigenvectors and positive variances.
/// @return Inverse square root times the principal rotation.
Covariance3 whitening(const PositionBasis& basis) noexcept {
    auto result = basis.axes;
    for (unsigned i = 0; i < 3; ++i) {
        const double sigma = std::sqrt(basis.variance_m2[i]);
        for (auto& coefficient : result[i])
            coefficient /= sigma;
    }
    return result;
}
} // namespace

/// @brief Preserve the velocity blocks and floor only the relative position eigenvalues.
std::expected<Flow, Error> condition_orbital(const Gaussian& state, double radius_m,
                                             Conditioning policy,
                                             Remediation& diagnostics) noexcept {
    if (!(radius_m > 0.) || !std::isfinite(radius_m)) return std::unexpected(Error::invalid_input);
    if (policy == Conditioning::strict) return condition(state);
    if (policy != Conditioning::cara || !finite(state.mean.position_m) ||
        !finite(state.mean.velocity_mps))
        return std::unexpected(Error::invalid_input);
    if (!finite(state.velocity_position_m2ps) || !finite(state.velocity_m2ps2) ||
        transpose(state.velocity_m2ps2) != state.velocity_m2ps2)
        return std::unexpected(Error::covariance);
    auto position = state.position_m2;
    const auto basis = detail::orbital_metric(position, radius_m, diagnostics);
    if (!basis) return std::unexpected(basis.error());
    const auto u = product(state.velocity_position_m2ps, transpose(whitening(*basis)));
    auto residual = state.velocity_m2ps2;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j <= i; ++j)
            residual[i][j] = residual[j][i] = state.velocity_m2ps2[i][j] - dot(u[i], u[j]);
    if (!finite(residual)) return std::unexpected(Error::numerical_range);
    return Flow{state.mean, position, state.velocity_position_m2ps, residual, *basis};
}

namespace {
/// @brief First and second variations of a Gaussian after whitening at the epoch.
struct Expansion {
    Vec3 velocity{};      ///< Standardized velocity.
    Vec3 acceleration{};  ///< Standardized acceleration.
    Covariance3 first{};  ///< Linear covariance coefficient.
    Covariance3 second{}; ///< Quadratic covariance coefficient.
    double log_first{};   ///< Linear log-determinant coefficient.
    double log_second{};  ///< Quadratic log-determinant coefficient.
    bool straight{};      ///< Exact frozen-covariance, constant-velocity case.
};

/// @brief Common data for the inward Gaussian flux on a sphere.
struct Field {
    Vec3 origin{};          ///< Conditional mean velocity at zero separation.
    Covariance3 change{};   ///< Conditional velocity gradient times the radius.
    Covariance3 noise{};    ///< Conditional covariance in CARA mode, its lower factor otherwise.
    Vec3 center{};          ///< Whitened vector from the mean to the origin.
    Covariance3 sphere{};   ///< Whitened sphere coordinate map.
    Vec3 axis{};            ///< Polar direction opposing the velocity at zero.
    Vec3 tangent{};         ///< First transverse direction.
    Vec3 normal{};          ///< Second transverse direction.
    double log_factor{};    ///< Log density normalization times radius squared.
    double frequency{};     ///< Local standardized motion and covariance change per second.
    bool deterministic{};   ///< Vanishing conditional velocity dispersion.
    const Field* earlier{}; ///< Density before an orbital peak.
    const Field* later{};   ///< Density after an orbital peak.
    Vec3 odd{};  ///< Odd cross terms removed from the time derivative of precision times position.
    Vec3 even{}; ///< Even cross terms removed from the corresponding second derivative.
    double spacing{};    ///< Time difference from an orbital peak in seconds.
    double transition{}; ///< Half width for the finite-noise transition across the horizon.
    bool split{};        ///< A single velocity sign change can be isolated on each meridian.
    std::optional<Expansion> expansion; ///< Present for the analytical time reduction.
    std::optional<Vec3> cara_velocity;  ///< Nominal drift in the CARA nonpositive-variance limit.
    bool conditional_limit{}; ///< The reduced Hall method uses the conditional drift at zero
                              ///< dispersion.
    bool mixed{}; ///< The CARA radial variance has both positive and negative directions.
    mutable std::size_t nonpositive{}; ///< Angular evaluations at nonpositive variance.
    mutable std::size_t negative{};    ///< Subset evaluated at strictly negative variance.
};

/**
 * @brief Prepare Gaussian flow data and optional time derivatives.
 * @param flow Joint position and conditional velocity data.
 * @param radius Collision radius in meters.
 * @param arc Epoch model for the analytical time reduction, or null for a rate.
 * @param conditional_limit Retain the conditional drift at zero variance in the Hall time
 * reduction.
 * @return Prepared field or input error.
 */
std::expected<Field, Error> prepare(const Flow& flow, double radius, const Arc* arc,
                                    bool conditional_limit = false) noexcept {
    if (!(radius > 0) || !std::isfinite(radius) || !finite(flow.mean.position_m) ||
        !finite(flow.mean.velocity_mps))
        return std::unexpected(Error::invalid_input);
    Covariance3 w{};
    double log_determinant{};
    if (flow.cara) {
        for (const auto variance : flow.cara->variance_m2) {
            if (!(variance > 0.) || !std::isfinite(variance))
                return std::unexpected(Error::covariance);
            log_determinant -= .5 * std::log(variance);
        }
        w = whitening(*flow.cara);
    } else {
        const auto l = factor(flow.position_m2, false);
        if (!l) return std::unexpected(Error::covariance);
        w = whitening(*l);
    }
    const auto noise = factor(flow.residual_m2ps2, true);
    if ((!flow.cara && !noise) || !finite(flow.velocity_position_m2ps) ||
        !finite(flow.residual_m2ps2) || transpose(flow.residual_m2ps2) != flow.residual_m2ps2)
        return std::unexpected(Error::covariance);
    const auto b = product(flow.velocity_position_m2ps, transpose(w));
    const auto wb = product(w, b);
    const auto velocity = apply_map(w, flow.mean.velocity_mps);
    Field f{};
    f.frequency = norm(velocity) + magnitude(wb);
    f.center = apply_map(w, flow.mean.position_m);
    f.origin = add(flow.mean.velocity_mps, -1., apply_map(b, f.center));
    f.noise = flow.cara ? flow.residual_m2ps2 : *noise;
    f.deterministic = flow.residual_m2ps2 == Covariance3{};
    f.change = product(b, w);
    f.sphere = w;
    f.log_factor = 2 * std::log(radius) - 1.5 * log_tau + log_determinant;
    for (int i = 0; i < 3; ++i) {
        if (!flow.cara) f.log_factor += std::log(w[i][i]);
        f.center[i] = -f.center[i];
        for (int j = 0; j < 3; ++j) {
            f.change[i][j] *= radius;
            f.sphere[i][j] *= radius;
        }
    }
    double spread = noise ? magnitude(*noise) : 0.;
    if (flow.cara) {
        f.cara_velocity = flow.mean.velocity_mps;
        f.conditional_limit = conditional_limit;
        if (!noise) {
            // A rejected Cholesky pivot need not be negative. The largest
            // eigenvalue bounds the radial variance even for singular noise.
            const auto basis = detail::principal(f.noise);
            if (!basis) return std::unexpected(basis.error());
            const auto& values = basis->variance_m2;
            f.deterministic = values.back() <= 0.;
            if (!f.deterministic) spread = std::sqrt(values.back());
            if (values.front() < 0. && values.back() > 0.) {
                f.mixed = true;
                // The pole has the isolated sign. Each meridian has two variance zeros.
                f.axis = basis->axes[values[1] <= 0. ? 2 : 0];
            }
        }
        if (f.deterministic && !conditional_limit) {
            f.origin = flow.mean.velocity_mps;
            f.change = {};
        }
    }
    const double speed = norm(f.origin);
    if (!std::isfinite(speed) || !std::isfinite(f.frequency) || !finite(f.center) ||
        !finite(f.change) || !finite(f.sphere) || !std::isfinite(f.log_factor))
        return std::unexpected(Error::numerical_range);
    // Isolate the narrow layer where dispersion smooths the positive part
    // of the inward speed. At its edges the drift exceeds ten standard
    // deviations when the velocity gradient satisfies this bound.
    f.split = magnitude(f.change) < .1 * speed && spread < .075 * speed;
    if (f.split) f.transition = 16 * spread / speed;

    if (!f.mixed || f.split) {
        f.axis = {1, 0, 0};
        if (speed > 0)
            for (int i = 0; i < 3; ++i)
                f.axis[i] = -f.origin[i] / speed;
    }
    f.tangent = cross(f.axis, std::abs(f.axis[0]) < .8 ? Vec3{1, 0, 0} : Vec3{0, 1, 0});
    const double length = norm(f.tangent);
    for (auto& x : f.tangent)
        x /= length;
    f.normal = cross(f.axis, f.tangent);
    if (arc) {
        if (!finite(arc->acceleration_mps2)) return std::unexpected(Error::invalid_input);
        Expansion e{};
        e.velocity = velocity;
        e.acceleration = apply_map(w, arc->acceleration_mps2);
        e.second = product(product(w, arc->epoch.velocity_m2ps2), transpose(w));
        for (int i = 0; i < 3; ++i) {
            e.log_first += 2 * wb[i][i];
            e.log_second += e.second[i][i];
            for (int j = 0; j < 3; ++j) {
                e.first[i][j] = wb[i][j] + wb[j][i];
                e.log_second -= .5 * e.first[i][j] * e.first[i][j];
            }
        }
        e.straight = arc->acceleration_mps2 == Vec3{} && arc->epoch.velocity_m2ps2 == Covariance3{};
        f.expansion = e;
    }
    return f;
}

/// @brief One positive weight and abscissa on the interval [-1,1].
struct Node {
    double x{};      ///< Polar integration abscissa.
    double weight{}; ///< Gauss-Legendre weight.
};
/// @brief Storage for the maximum angular order.
using Rule = std::array<Node, 128>;

/**
 * @brief Generate a symmetric Gauss-Legendre rule by Newton iteration.
 * @param n Even degree from four through 128.
 * @return Abscissas and weights, with the first n entries used.
 */
Rule make_rule(unsigned n) noexcept {
    Rule rule{};
    for (unsigned k = 0; k < n / 2; ++k) {
        double x = std::cos(pi * (k + .75) / (n + .5)), derivative = 0.;
        for (unsigned it = 0; it < 12; ++it) {
            double a = 1, b = x;
            for (unsigned j = 2; j <= n; ++j) {
                const double next = ((2 * j - 1) * x * b - (j - 1) * a) / j;
                a = b;
                b = next;
            }
            derivative = n * (a - x * b) / (1 - x * x);
            const auto next = x - b / derivative;
            if (std::abs(next - x) <= std::numeric_limits<double>::epsilon()) break;
            x = next;
        }
        const double w = 2 / ((1 - x * x) * derivative * derivative);
        rule[k] = {-x, w};
        rule[n - 1 - k] = {x, w};
    }
    return rule;
}

/**
 * @brief Compute the radial mean of the conditional velocity.
 * @param f Gaussian surface field.
 * @param n Outward sphere normal.
 * @return Outward mean radial velocity in meters per second.
 */
double outward(const Field& f, Vec3 n) noexcept {
    return dot(n, add(f.origin, 1., apply_map(f.change, n)));
}

/**
 * @brief Compute the expected negative part of a normal radial velocity.
 * @param f Gaussian surface field.
 * @param n Outward unit normal.
 * @return Nonnegative inward speed in meters per second.
 */
double inward(const Field& f, Vec3 n) noexcept {
    const double mean = outward(f, n);
    double sigma{};
    if (f.cara_velocity) {
        const double variance = dot(n, apply_map(f.noise, n));
        if (!std::isfinite(variance)) return std::numeric_limits<double>::quiet_NaN();
        if (variance <= 0.) {
            ++f.nonpositive;
            if (variance < 0.) ++f.negative;
            return std::max(0., f.conditional_limit ? -mean : -dot(*f.cara_velocity, n));
        }
        sigma = std::sqrt(variance);
    } else {
        sigma = norm(apply_map(transpose(f.noise), n));
    }
    if (sigma == 0) return std::max(0., -mean);
    const double z = mean / sigma;
    if (z < -39) return -mean;
    if (z > 39) return 0.;
    const double density = std::exp(-.5 * z * z) / std::sqrt(2 * pi);
    if (z > 8.) {
        // Evaluate 1-z*Q(z)/phi(z) directly by the Laplace continued fraction.
        // Subtracting two separately rounded subnormal tails can reverse its sign.
        double tail = 0.;
        for (int i = 24; i > 0; --i)
            tail = i / (z + tail);
        return sigma * density * (tail / (z + tail));
    }
    return sigma * (density - .5 * z * std::erfc(z / std::numbers::sqrt2));
}

/**
 * @brief Compute the contribution at one surface normal.
 * @param f Gaussian surface field with optional quadratic time expansion.
 * @param n Outward unit normal.
 * @return Local entry mass or rate, then first and second raw time moments.
 */
std::expected<Vec3, Error> contribution(const Field& f, Vec3 n) noexcept {
    const auto residual = add(f.center, 1., apply_map(f.sphere, n));
    double q = dot(residual, residual);
    double mean = 0., variance = 0., log_scale = f.log_factor;
    if (f.earlier) {
        const auto increment = [&](const Field& neighbor) {
            const auto r = add(neighbor.center, 1., apply_map(neighbor.sphere, n));
            return (dot(r, r) - q) - 2 * (neighbor.log_factor - f.log_factor);
        };
        const double odd = dot(f.odd, n), even = dot(f.even, n);
        const double minus = increment(*f.earlier) + even - odd,
                     plus = increment(*f.later) + even + odd;
        const double curvature = minus + plus;
        if (!(curvature > 0)) return std::unexpected(Error::nonpositive_curvature);
        const double shift = (minus - plus) / (2 * curvature);
        variance = 2 * f.spacing * f.spacing / curvature;
        mean = f.spacing * shift;
        q = std::max(0., q - .5 * curvature * shift * shift);
        log_scale += .5 * (log_tau + std::log(variance));
    } else if (f.expansion) {
        const auto& e = *f.expansion;
        const auto dz = apply_map(e.first, residual);
        const auto shifted = add(e.velocity, 1., dz);
        const double linear = e.log_first - dot(residual, add(dz, 2., e.velocity));
        const double quadratic =
            e.log_second + dot(shifted, shifted) -
            dot(residual, add(e.acceleration, 1., apply_map(e.second, residual)));
        if (!std::isfinite(linear) || !std::isfinite(quadratic))
            return std::unexpected(Error::numerical_range);
        if (!(quadratic > 0)) return std::unexpected(Error::nonpositive_curvature);
        variance = 1. / quadratic;
        mean = -.5 * linear * variance;
        if (e.straight) {
            const auto miss = add(residual, -mean, e.velocity);
            q = dot(miss, miss);
        } else
            q = std::fma(.5 * linear, mean, q);
        log_scale += .5 * (log_tau + std::log(variance));
    }
    const double speed = inward(f, n);
    if (!std::isfinite(speed) || speed < 0 || !std::isfinite(q))
        return std::unexpected(Error::numerical_range);
    if (speed == 0.) return Vec3{};
    const double weight = std::exp(log_scale + std::log(speed) - .5 * q);
    const Vec3 values{weight, weight * mean, weight * (variance + mean * mean)};
    if (!finite(values)) return std::unexpected(Error::numerical_range);
    return values;
}

/**
 * @brief Find the endpoint of the inward meridian when a sign change is unique.
 * @param f Gaussian surface field.
 * @param direction Unit azimuthal direction perpendicular to the polar axis.
 * @return Integration endpoint in radians, pi when no split is used.
 */
double meridian_end(const Field& f, Vec3 direction) noexcept {
    if (!f.split) return pi;
    if (f.change == Covariance3{}) return .5 * pi;
    double left = 0., right = pi;
    for (unsigned i = 0; i < 48; ++i) {
        const auto mid = std::midpoint(left, right);
        const auto n = add(add({}, std::cos(mid), f.axis), std::sin(mid), direction);
        if (outward(f, n) < 0)
            left = mid;
        else
            right = mid;
    }
    return std::midpoint(left, right);
}

/// @brief Compensated scalar accumulation.
struct Sum {
    double value{};      ///< Accumulated terms.
    double correction{}; ///< Most recent rounding residual.

    /**
     * @brief Add a weighted term.
     * @param term Contribution to the integral.
     */
    void push(double term) noexcept {
        const double delta = term - correction;
        const double next = value + delta;
        correction = (next - value) - delta;
        value = next;
    }
};

/// @brief Split polar and azimuthal angles at fixed distances in principal standard deviations.
/// @details The endpoints retain both Gaussian tails. A single normal contributes at most 26
/// edges per circle. Two transverse components, quadrants and the velocity horizon fit in 64.
struct Panels {
    std::array<double, 64> edges{}; ///< Adjacent boundaries in radians.
    unsigned count{};               ///< Number of entries in use.

    /// @brief Add both roots of a cosine projection on the complete unit circle.
    /// @param projection Normalized component of a surface point.
    /// @param phase Angular origin of the measured direction.
    void roots(double projection, double phase) {
        if (!(std::abs(projection) < 1.)) return;
        const double angle = std::acos(projection);
        for (const double t : {phase + angle, phase - angle}) {
            const auto u = std::fmod(t, 2. * pi);
            edges[count++] = u < 0. ? u + 2. * pi : u;
        }
    }

    /// @brief Add boundaries at resolved Gaussian distances for one projected coordinate.
    /// @param offset Signed displacement of the center in standard deviations.
    /// @param radius Projected circle radius in standard deviations.
    /// @param phase Absent for the polar interval, otherwise the axis angle on a full circle.
    void marginal(double offset, double radius, std::optional<double> phase = {}) {
        if (radius <= 4.) return;
        for (double z : {-32., -16., -8., -4., -2., -1., 0., 1., 2., 4., 8., 16., 32.}) {
            const double x = (z - offset) / radius;
            if (phase)
                roots(x, *phase);
            else if (std::abs(x) < 1.)
                edges[count++] = std::acos(x);
        }
    }

    /// @brief Order the distinct edges before integrating the intervening panels.
    void sort() {
        const auto end = edges.begin() + count;
        std::sort(edges.begin(), end);
        count = static_cast<unsigned>(std::unique(edges.begin(), end) - edges.begin());
    }
};

/// @brief Resolve narrow position density in principal coordinates without truncating the sphere.
/// @param f CARA position field with principal whitening rows.
/// @param rule Polar and azimuthal Gauss nodes on each panel.
/// @param order Number of nodes per panel.
/// @param push Accumulate one weighted direction or report an exhausted budget.
/// @return Success or the first integration failure.
std::expected<void, Error> principal_sphere(const Field& f, const Rule& rule, unsigned order,
                                            const auto& push) {
    auto axes = f.sphere;
    Vec3 scale{};
    for (unsigned k = 0; k < 3; ++k) {
        scale[k] = norm(axes[k]);
        if (!(scale[k] > 0. && std::isfinite(scale[k])))
            return std::unexpected(Error::numerical_range);
        for (double& x : axes[k])
            x /= scale[k];
    }
    const auto drift = apply_map(axes, *f.cara_velocity);
    Panels polar{{0., .5 * pi, pi}, 3};
    polar.marginal(f.center[0], scale[0]);
    polar.sort();
    for (unsigned p = 1; p < polar.count; ++p) {
        const double half = .5 * (polar.edges[p] - polar.edges[p - 1]);
        for (unsigned i = 0; i < order; ++i) {
            const double theta = polar.edges[p - 1] + half * (1. + rule[i].x);
            const double st = std::sin(theta), ct = std::cos(theta);
            const auto axial = add({}, ct, axes[0]);
            Panels rings{{0., .5 * pi, pi, 1.5 * pi, 2. * pi}, 5};
            rings.marginal(f.center[1], scale[1] * st, 0.);
            rings.marginal(f.center[2], scale[2] * st, .5 * pi);
            const auto speed = st * std::hypot(drift[1], drift[2]);
            if (speed > 0.) rings.roots(-drift[0] * ct / speed, std::atan2(drift[2], drift[1]));
            rings.sort();
            for (unsigned q = 1; q < rings.count; ++q) {
                const double width = .5 * (rings.edges[q] - rings.edges[q - 1]);
                for (unsigned j = 0; j < order; ++j) {
                    const double phi = rings.edges[q - 1] + width * (1. + rule[j].x);
                    const auto n =
                        add(add(axial, st * std::cos(phi), axes[1]), st * std::sin(phi), axes[2]);
                    auto result = push(n, st * half * width * rule[i].weight * rule[j].weight);
                    if (!result) return result;
                }
            }
        }
    }
    return {};
}

/// @brief Split a meridian at radial variance zeros and velocity sign changes.
/// @param f Surface field with both positive and negative variance directions.
/// @param direction Azimuthal unit vector perpendicular to the polar axis.
/// @param[in,out] edges Initial conditional horizon and its two transition edges.
/// @return Number of distinct endpoints ordered from zero to pi.
unsigned mixed_edges(const Field& f, Vec3 direction, std::array<double, 8>& edges) noexcept {
    unsigned count = f.split ? 4u : 1u;
    edges[count++] = pi;
    const auto append = [&](double angle) { edges[count++] = angle < 0. ? angle + pi : angle; };
    // n = u cos(theta) + v sin(theta). The radial variance is a constant
    // plus a sinusoid in 2 theta, even when the pole follows the drift.
    const auto u = apply_map(f.noise, f.axis), v = apply_map(f.noise, direction);
    const double a = dot(f.axis, u), b = dot(f.axis, v), c = dot(direction, v);
    const double x = std::midpoint(a, -c), offset = std::midpoint(a, c);
    const double length = std::hypot(x, b);
    if (length > 0. && std::abs(offset) <= length) {
        const double phase = std::atan2(b, x), root = std::acos(-offset / length);
        append(.5 * (phase + root));
        append(.5 * (phase - root));
    }
    if (!f.conditional_limit)
        append(std::atan2(-dot(*f.cara_velocity, f.axis), dot(*f.cara_velocity, direction)));
    const auto end = edges.begin() + count;
    std::sort(edges.begin(), end);
    return static_cast<unsigned>(std::unique(edges.begin(), end) - edges.begin());
}

/**
 * @brief Integrate the polar angle and a uniform periodic azimuth grid.
 * @param f Gaussian surface field.
 * @param order Polar node count.
 * @param effective_fraction Effective fraction of solid angle supporting the integrated flux.
 * @param[in,out] spent Count of attempted nodes, even in a partial rule.
 * @param allowance Remaining angular node budget.
 * @param localized Use principal Gaussian panels to resolve very narrow CARA marginals.
 * @return Angularly integrated rate or mass and raw time moments.
 */
std::expected<Vec3, Error> sphere(const Field& f, unsigned order, double& effective_fraction,
                                  std::size_t& spent, std::size_t allowance,
                                  bool localized) noexcept {
    static const std::array rules{make_rule(4),  make_rule(8),  make_rule(16),
                                  make_rule(32), make_rule(64), make_rule(128)};
    const auto& rule = rules[std::countr_zero(order) - 2];
    std::array<Sum, 3> sums{};
    double maximum{}, squares{};
    const auto push = [&](Vec3 n, double w) -> std::expected<void, Error> {
        if (spent >= allowance) return std::unexpected(Error::work_limit);
        ++spent;
        const auto term = contribution(f, n);
        if (!term) return std::unexpected(term.error());
        for (int k = 0; k < 3; ++k)
            sums[k].push(w * (*term)[k]);
        const double amplitude = (*term)[0];
        if (amplitude > maximum) {
            const double ratio = maximum / amplitude;
            squares *= ratio * ratio;
            maximum = amplitude;
        }
        if (amplitude > 0) {
            const double ratio = amplitude / maximum;
            squares += w * ratio * ratio;
        }
        return {};
    };
    if (localized) {
        const auto result = principal_sphere(f, rule, order, push);
        if (!result) return std::unexpected(result.error());
    } else
        for (unsigned j = 0; j < 2 * order; ++j) {
            const double phi = pi * j / order;
            const auto direction = add(add({}, std::cos(phi), f.tangent), std::sin(phi), f.normal);
            const double horizon = meridian_end(f, direction);
            std::array<double, 8> edges{0., horizon - f.transition, horizon,
                                        horizon + f.transition};
            const unsigned count = f.mixed             ? mixed_edges(f, direction, edges)
                                   : f.transition > 0. ? 4u
                                                       : 2u;
            for (unsigned band = 0; band + 1 < count; ++band) {
                const double half = (edges[band + 1] - edges[band]) / 2.;
                if (half == 0.) continue;
                for (unsigned i = 0; i < order; ++i) {
                    // Quadratic approach to a variance zero removes the square-root singularity.
                    const double angle = .5 * pi * rule[i].x;
                    const double u = f.mixed ? std::sin(angle) : rule[i].x;
                    const double weight = f.mixed ? .5 * pi * std::cos(angle) : 1.;
                    const double theta = edges[band] + half * (u + 1.);
                    const double st = std::sin(theta);
                    const auto n = add(add({}, std::cos(theta), f.axis), st, direction);
                    const auto result = push(n, weight * half * rule[i].weight * st * pi / order);
                    if (!result) return std::unexpected(result.error());
                }
            }
        }
    if (maximum > 0 && squares > 0) {
        const double integral = sums[0].value / maximum;
        effective_fraction = std::min(1., integral * integral / (4 * pi * squares));
    }
    const Vec3 result{sums[0].value, sums[1].value, sums[2].value};
    if (!finite(result)) return std::unexpected(Error::numerical_range);
    return result;
}

/**
 * @brief Validate relative and absolute convergence settings.
 * @param relative Relative change fraction.
 * @param absolute Absolute change allowance.
 * @return True for finite, nonnegative tolerances with a meaningful relative term.
 */
bool tolerances(double relative, double absolute) noexcept {
    return relative > 0 && relative < 1 && std::isfinite(absolute) && absolute >= 0;
}

/// @brief Angular quadrature result, with optional rate moments.
struct Integral {
    Rate diagnostic; ///< Zeroth integral and numerical refinement details.
    Vec3 moments;    ///< Integrated mass or rate and raw time moments.
};

/**
 * @brief Double both angular orders until two successive changes agree.
 * @param f Prepared Gaussian field.
 * @param options Angular limits and tolerances.
 * @param allowance Remaining angular node budget.
 * @param[in,out] work Optional cumulative angular work and last-change diagnostics.
 * @return Full angular integral and diagnostics or failure.
 */
std::expected<Integral, Error> angular(const Field& f, Surface options, std::size_t allowance,
                                       Work* work = nullptr) noexcept {
    if (!tolerances(options.relative_tolerance, options.absolute_tolerance) ||
        options.max_order < 8 || options.max_order > 128 || !std::has_single_bit(options.max_order))
        return std::unexpected(Error::invalid_input);
    Vec3 previous{};
    std::size_t nodes = 0;
    unsigned stable = 0;
    std::optional<double> last_delta;
    const auto account = [&]() {
        if (work && last_delta)
            work->angular_delta = std::max(work->angular_delta.value_or(0.), *last_delta);
    };
    const bool localized = f.cara_velocity && 2 * magnitude(f.sphere) > options.max_order;
    for (unsigned order = 4; order <= options.max_order; order *= 2) {
        if (!localized && !f.mixed &&
            (f.transition > 0 ? 6 : 2) * order * order > allowance - nodes) {
            account();
            return std::unexpected(Error::work_limit);
        }
        double effective_fraction{};
        std::size_t spent{};
        const auto sample =
            sphere(f, order, effective_fraction, spent, allowance - nodes, localized);
        nodes += spent;
        if (work) work->nodes += spent;
        if (!sample) {
            account();
            return std::unexpected(sample.error());
        }
        const double integral = (*sample)[0];
        const double delta = std::abs(integral - previous[0]);
        if (order > 4) last_delta = delta;
        bool agrees = order > 4 &&
                      delta <= options.absolute_tolerance + options.relative_tolerance * integral;
        if (f.expansion || f.earlier) {
            const double middle_scale = std::sqrt(integral) * std::sqrt((*sample)[2]);
            agrees =
                agrees &&
                std::abs((*sample)[1] - previous[1]) <= options.relative_tolerance * middle_scale &&
                std::abs((*sample)[2] - previous[2]) <= options.relative_tolerance * (*sample)[2];
        }
        stable = agrees ? stable + 1 : 0;
        // Avoid accepting a coarse grid that missed the same localized flux twice.
        if (stable >= 2 && (localized ? order >= 32 : 2 * magnitude(f.sphere) <= order)) {
            account();
            bool unresolved = integral == 0.;
            if (unresolved && f.deterministic && f.origin == Vec3{}) {
                // n^T K n is nonnegative in every direction if the symmetric
                // part is PSD. An outward dilation has zero inward flux.
                auto symmetric = f.change;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < i; ++j)
                        symmetric[i][j] = symmetric[j][i] =
                            std::midpoint(f.change[i][j], f.change[j][i]);
                unresolved = !factor(symmetric, true);
            }
            if ((f.expansion || f.earlier) && integral == 0)
                return std::unexpected(Error::numerical_range);
            if (integral > 0 && !std::isnormal(integral)) {
                if (f.expansion || f.earlier) return std::unexpected(Error::numerical_range);
                if (work) work->underflow = true;
                return Integral{{0., delta, order, nodes, true}, {}};
            }
            if (work) work->underflow |= unresolved;
            return Integral{{integral, delta, order, nodes, unresolved, effective_fraction},
                            *sample};
        }
        previous = *sample;
    }
    account();
    return std::unexpected(Error::surface_convergence);
}

/**
 * @brief Propagate the epoch joint Gaussian using the ballistic error transition.
 * @param arc Initial distribution and deterministic mean acceleration.
 * @param t Elapsed SI seconds.
 * @return Propagated joint Gaussian before conditioning.
 */
Gaussian propagate(const Arc& arc, double t) noexcept {
    auto state = arc.epoch;
    state.mean.position_m =
        add(state.mean.position_m, t, add(state.mean.velocity_mps, .5 * t, arc.acceleration_mps2));
    state.mean.velocity_mps = add(state.mean.velocity_mps, t, arc.acceleration_mps2);
    const auto& b = arc.epoch.velocity_position_m2ps;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double c = state.velocity_m2ps2[i][j];
            state.position_m2[i][j] =
                std::fma(t, std::fma(t, c, b[i][j] + b[j][i]), state.position_m2[i][j]);
            state.velocity_position_m2ps[i][j] = std::fma(t, c, b[i][j]);
        }
    return state;
}

/// @brief Local evaluation state shared by mesh refinement and peak searches.
struct Study {
    const Path& path;   ///< Supply deterministic states in the requested time window.
    double radius;      ///< Combined radius in meters.
    Options options;    ///< Numerical and work limits.
    Work& work;         ///< Charged time and angular evaluations, retained on failure.
    History history{};  ///< Cumulative work and successful measurements.
    double frequency{}; ///< Largest measured standardized rate of motion.

    /**
     * @brief Evaluate the supplied path while charging the work budget.
     * @param t Offset in seconds.
     * @return Time sample or explicit fault.
     */
    std::expected<Point, Error> at(double t) {
        if (work.samples >= options.max_samples) return std::unexpected(Error::work_limit);
        ++work.samples;
        const auto state = path(t);
        if (!state) return std::unexpected(state.error());
        const auto field = prepare(*state, radius, nullptr);
        if (!field) return std::unexpected(field.error());
        frequency = std::max(frequency, field->frequency);
        const auto result =
            angular(*field, options.surface, options.max_nodes - history.nodes, &work);
        if (!result) return std::unexpected(result.error());
        history.nodes += result->diagnostic.nodes;
        history.quality.nonpositive_directions += field->nonpositive;
        history.quality.negative_directions += field->negative;
        ++history.quality.evaluations;
        history.quality.underflow |= result->diagnostic.underflow;
        history.quality.angular_delta =
            std::max(history.quality.angular_delta, result->diagnostic.refinement_delta);
        return Point{t, result->diagnostic};
    }

    /**
     * @brief Refine a grid maximum by comparing the two half-bracket midpoints.
     * @param best Highest sampled point so far.
     * @param left Earlier bracket edge in seconds.
     * @param right Later bracket edge in seconds.
     * @return Numerical maximum or fault during a probe.
     */
    std::expected<Peak, Error> refine(Point best, double left, double right) {
        for (unsigned i = 0; i < options.peak_iterations; ++i) {
            const double a = std::midpoint(left, best.time_s),
                         b = std::midpoint(best.time_s, right);
            if (!(left < a && a < best.time_s && best.time_s < b && b < right)) break;
            const auto x = at(a);
            if (!x) return std::unexpected(x.error());
            const auto y = at(b);
            if (!y) return std::unexpected(y.error());
            history.probes += 2;
            if (x->rate.per_s > best.rate.per_s && x->rate.per_s >= y->rate.per_s) {
                right = best.time_s;
                best = *x;
            } else if (y->rate.per_s > best.rate.per_s) {
                left = best.time_s;
                best = *y;
            } else {
                left = a;
                right = b;
            }
        }
        return Peak{best.time_s, best.rate.per_s, left, right, false};
    }

    /**
     * @brief Find local maxima while coalescing exactly equal plateaus.
     * @return Successful completion or the first peak refinement error.
     */
    std::expected<void, Error> maxima() {
        const auto& points = history.samples;
        const auto last = points.size() - 1;
        for (std::size_t i = 0; i <= last; ++i) {
            const auto& p = points[i];
            if (p.rate.per_s == 0) continue;
            std::size_t j = i;
            while (j < last && points[j + 1].rate.per_s == p.rate.per_s)
                ++j;
            if ((!i || points[i - 1].rate.per_s < p.rate.per_s) &&
                (j == last || points[j + 1].rate.per_s < p.rate.per_s)) {
                if (!i || j == last) {
                    history.peaks.push_back({p.time_s, p.rate.per_s, points[i ? i - 1 : i].time_s,
                                             points[j == last ? j : j + 1].time_s, true});
                } else {
                    const auto peak =
                        refine(points[i + (j - i) / 2], points[i - 1].time_s, points[j + 1].time_s);
                    if (!peak) return std::unexpected(peak.error());
                    history.peaks.push_back(*peak);
                }
            }
            i = j;
        }
        return {};
    }
};
} // namespace

/// @brief Preserve both marginal blocks and velocity-position dependence on a ballistic arc.
std::expected<Gaussian, Error> gaussian_at(const Arc& arc, double time_s) noexcept {
    const auto epoch = condition(arc.epoch);
    if (!epoch) return std::unexpected(epoch.error());
    if (!std::isfinite(time_s) || !finite(arc.acceleration_mps2))
        return std::unexpected(Error::invalid_input);
    const auto state = propagate(arc, time_s);
    const auto valid = condition(state);
    if (!valid) return std::unexpected(valid.error());
    return state;
}

/// @brief Check the full epoch distribution before evaluating a propagated field.
std::expected<Flow, Error> state_at(const Arc& arc, double time_s) noexcept {
    const auto state = condition(arc.epoch);
    if (!state) return std::unexpected(state.error());
    if (!std::isfinite(time_s) || !finite(arc.acceleration_mps2))
        return std::unexpected(Error::invalid_input);
    return condition(propagate(arc, time_s));
}

/// @brief Validate time and angular controls together with the interpretation.
bool valid(Options options) noexcept {
    const auto& surface = options.surface;
    return std::isfinite(options.max_step_s) && options.max_step_s > 0 &&
           tolerances(options.relative_tolerance, options.absolute_tolerance) &&
           tolerances(surface.relative_tolerance, surface.absolute_tolerance) &&
           std::has_single_bit(surface.max_order) && surface.max_order >= 8 &&
           surface.max_order <= 128 && options.max_refinements &&
           options.max_refinements <= Options::refinement_limit && options.peak_iterations <= 24 &&
           options.max_samples <= 1'000'001 && interpret(0., options.probability).has_value();
}

/// @brief Preserve the raw count even when it contradicts a single-entry assumption.
std::expected<Evidence, Error> interpret(double nc, Probability interpretation) noexcept {
    if (!std::isfinite(nc) || nc < 0) return std::unexpected(Error::invalid_input);
    Evidence result{nc, std::min(1., nc), interpretation, std::nullopt};
    switch (interpretation) {
    case Probability::count_only:
        break;
    case Probability::single_entry:
        if (nc <= 1) result.pc = nc;
        break;
    case Probability::poisson:
        result.pc = -std::expm1(-nc);
        break;
    default:
        return std::unexpected(Error::invalid_input);
    }
    return result;
}

/// @brief Condition the supplied velocity distribution and integrate inward flux.
std::expected<Rate, Error> instantaneous(Gaussian state, double radius_m,
                                         Surface surface) noexcept {
    Work work;
    Remediation diagnostics{};
    return detail::measure(state, radius_m, surface, work, Conditioning::strict, diagnostics);
}

/// @brief Integrate the ephemeris field over the sphere and preserve radial limit counts.
std::expected<Rate, Error> instantaneous_orbital(const Gaussian& state, double radius_m,
                                                 Surface surface, Conditioning policy,
                                                 Remediation& diagnostics) noexcept {
    Work work;
    return detail::measure(state, radius_m, surface, work, policy, diagnostics);
}

std::expected<Rate, Error> detail::measure(Gaussian state, double radius_m, Surface surface,
                                           Work& work, Conditioning policy,
                                           Remediation& diagnostics) noexcept {
    const auto flow = condition_orbital(state, radius_m, policy, diagnostics);
    if (!flow) return std::unexpected(flow.error());
    const auto field = prepare(*flow, radius_m, nullptr);
    if (!field) return std::unexpected(field.error());
    const auto result = angular(*field, surface, std::numeric_limits<std::size_t>::max(), &work);
    diagnostics.nonpositive_directions += field->nonpositive;
    diagnostics.negative_directions += field->negative;
    if (!result) return std::unexpected(result.error());
    return result->diagnostic;
}

/// @brief Approximate the time integral with the local quadratic exponent about epoch zero.
std::expected<Approximation, Error> hall_2d(Arc arc, double radius_m, Surface surface,
                                            Probability probability) noexcept {
    const auto flow = condition(arc.epoch);
    if (!flow) return std::unexpected(flow.error());
    const auto field = prepare(*flow, radius_m, &arc);
    if (!field) return std::unexpected(field.error());
    const auto result = angular(*field, surface, std::numeric_limits<std::size_t>::max());
    if (!result) return std::unexpected(result.error());
    const auto& rate = result->diagnostic;
    const auto evidence = interpret(rate.per_s, probability);
    if (!evidence) return std::unexpected(evidence.error());
    const double mean = result->moments[1] / rate.per_s;
    const double variance = std::fma(-mean, mean, result->moments[2] / rate.per_s);
    if (!(variance > 0) || !std::isfinite(variance)) return std::unexpected(Error::numerical_range);
    return Approximation{*evidence,  mean,      std::sqrt(variance), rate.refinement_delta,
                         rate.order, rate.nodes};
}

/// @brief Integrate the three-time density model with two positive-weight angular rules.
std::expected<detail::Reduced, Error> detail::reduce(const std::array<Gaussian, 3>& triple,
                                                     double step_s, double radius_m,
                                                     Surface options, Conditioning policy,
                                                     Remediation& diagnostics) noexcept {
    std::array<Field, 3> fields{};
    for (int i = 0; i < 3; ++i) {
        auto flow = condition_orbital(triple[i], radius_m, policy, diagnostics);
        if (!flow) return std::unexpected(flow.error());
        const auto field = prepare(*flow, radius_m, nullptr, true);
        if (!field) return std::unexpected(field.error());
        fields[i] = *field;
    }
    auto& peak = fields[1];
    peak.earlier = &fields[0];
    peak.later = &fields[2];
    peak.spacing = step_s;
    // Differentiate P(t)r(t) by the product rule. A direct difference of the
    // product also contains cubic and quartic terms of the local interpolant.
    const auto precision = [&](int i) {
        return product(transpose(fields[i].sphere), fields[i].sphere);
    };
    const auto p0 = precision(1), p1 = precision(0), p2 = precision(2);
    const auto d1 = add(triple[0].mean.position_m, -1., triple[1].mean.position_m);
    const auto d2 = add(triple[2].mean.position_m, -1., triple[1].mean.position_m);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double a = (p2[i][j] - p1[i][j]) * .5;
            const double b = std::midpoint(p1[i][j], p2[i][j]) - p0[i][j];
            const double x = (d2[j] - d1[j]) * .5;
            const double y = std::midpoint(d1[j], d2[j]);
            peak.odd[i] += 2 * (a * y + b * x) / radius_m;
            peak.even[i] += 2 * b * y / radius_m;
        }
    const auto integral = angular(peak, options, std::numeric_limits<std::size_t>::max());
    if (!integral) return std::unexpected(integral.error());
    const auto& rate = integral->diagnostic;
    const double mean = integral->moments[1] / rate.per_s;
    const double variance = std::fma(-mean, mean, integral->moments[2] / rate.per_s);
    if (!(variance > 0) || !std::isfinite(variance)) return std::unexpected(Error::numerical_range);

    // The 50-point Lebedev rule has four complete octahedral orbits.
    // Per-node weights solve the even sphere moments through degree ten.
    Sum total{};
    for (int i = -3; i <= 3; ++i)
        for (int j = -3; j <= 3; ++j)
            for (int k = -3; k <= 3; ++k) {
                const int squared = i * i + j * j + k * k;
                double weight{};
                switch (squared) {
                case 1:
                    weight = 4. / 315;
                    break;
                case 2:
                    weight = 64. / 2835;
                    break;
                case 3:
                    weight = 27. / 1280;
                    break;
                case 11:
                    weight = 14641. / 725760;
                    break;
                default:
                    continue;
                }
                const double n = std::sqrt(static_cast<double>(squared));
                const auto term = contribution(peak, {i / n, j / n, k / n});
                if (!term) return std::unexpected(term.error());
                total.push(weight * (*term)[0]);
            }
    const auto evidence = interpret(rate.per_s, Probability::count_only);
    if (!evidence) return std::unexpected(evidence.error());
    diagnostics.nonpositive_directions += peak.nonpositive;
    diagnostics.negative_directions += peak.negative;
    return detail::Reduced{
        {*evidence, mean, std::sqrt(variance), rate.refinement_delta, rate.order, rate.nodes + 50},
        4 * pi * total.value};
}

namespace {
/// @brief Refine nested composite Simpson meshes before refining positive local maxima.
/// @param path State provider for this segment.
/// @param window Clipped integration limits.
/// @param radius_m Positive sphere radius in meters.
/// @param options Remaining budget for this segment.
/// @param[out] work Attempted samples and refinement diagnostics.
/// @return History or the first failure in this segment.
std::expected<History, Error> integrate_piece(const Path& path, Window window, double radius_m,
                                              Options options, Work& work) {
    const auto [begin, end] = window;
    const double duration = end - begin;
    if (!path || !std::isfinite(duration) || duration <= 0 || !valid(options) ||
        !std::isfinite(radius_m) || radius_m <= 0)
        return std::unexpected(Error::invalid_input);
    const auto panels = std::ceil(duration / options.max_step_s);
    if (panels > static_cast<double>(options.max_samples) || panels > 1'000'000)
        return std::unexpected(Error::work_limit);
    std::size_t n = std::max<std::size_t>(2, static_cast<std::size_t>(panels));
    n += n % 2;
    Study study{path, radius_m, options, work};
    auto& h = study.history;
    double previous = 0;
    unsigned stable = 0;
    for (unsigned level = 0; level <= options.max_refinements; ++level) {
        if (n >= options.max_samples) return std::unexpected(Error::work_limit);
        std::vector<Point> mesh(n + 1);
        Sum sum{};
        for (std::size_t i = 0; i <= n; ++i) {
            if (level && i % 2 == 0)
                mesh[i] = h.samples[i / 2];
            else {
                const auto t =
                    std::lerp(begin, end, static_cast<double>(i) / static_cast<double>(n));
                const auto point = study.at(t);
                if (!point) return std::unexpected(point.error());
                mesh[i] = *point;
            }
            if (i && mesh[i].time_s <= mesh[i - 1].time_s)
                return std::unexpected(Error::numerical_range);
            const auto weight = (i == 0 || i == n) ? 1. : (i % 2 ? 4. : 2.);
            sum.push(weight * mesh[i].rate.per_s);
        }
        h.samples = std::move(mesh);
        const double step = duration / static_cast<double>(n);
        const double nc = sum.value * (step / 3.);
        if (!std::isfinite(nc) || (nc == 0 && sum.value > 0))
            return std::unexpected(Error::numerical_range);
        h.refinement_delta = std::abs(nc - previous);
        h.refinements = level;
        work.refinements = level;
        if (level) work.time_delta = h.refinement_delta;
        stable = level && h.refinement_delta <=
                              options.absolute_tolerance + options.relative_tolerance * nc
                     ? stable + 1
                     : 0;
        if (stable >= 2 && step * study.frequency <= 1.) {
            if (nc == 0 && std::any_of(h.samples.begin(), h.samples.end(),
                                       [](const Point& p) { return p.rate.underflow; }))
                return std::unexpected(Error::numerical_range);
            auto status = study.maxima();
            if (!status) return std::unexpected(status.error());
            h.evidence = *interpret(nc, options.probability);
            h.quality.converged = true;
            h.quality.omitted_upper = 0.;
            return std::move(h);
        }
        previous = nc;
        n *= 2;
    }
    return std::unexpected(Error::time_convergence);
}

} // namespace

std::expected<History, Error> integrate(const Path& path, Window window, double radius_m,
                                        Options options) {
    Work work;
    return integrate_piece(path, window, radius_m, options, work);
}

/// @brief Check the epoch covariance before any propagation, including off-epoch windows.
std::expected<History, Error> integrate(Arc arc, Window window, double radius_m, Options options) {
    const auto epoch = condition(arc.epoch);
    if (!epoch) return std::unexpected(epoch.error());
    if (!finite(arc.acceleration_mps2)) return std::unexpected(Error::invalid_input);
    return integrate([&arc](double t) { return condition(propagate(arc, t)); }, window, radius_m,
                     options);
}
namespace {
/// @brief Round a nonnegative interval endpoint toward zero.
/// @param x Computed endpoint.
/// @return Lower bound after a single operation.
double down(double x) noexcept {
    return std::nextafter(std::max(x, 0.), 0.);
}
/// @brief Round a nonnegative interval endpoint upward.
/// @param x Computed endpoint.
/// @return Upper bound after a single operation.
double up(double x) noexcept {
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}
/// @brief Bound the integral independently of Simpson convergence by left-end rectangles.
/// @param h Final samples in chronological order.
/// @param v Provider guarantees on the physical rate and nodal errors.
/// @return Conditional bounds, absent on range failure or contradictory measurements.
std::optional<CountBounds> enclose(const History& h, Variation v) noexcept {
    CountBounds count{};
    // Propagate the feasible range at each node. Pairwise agreement alone
    // cannot rule out gradual drift across many overlapping uncertainty bands.
    const auto first = h.samples.front().rate.per_s;
    double low = down(first - v.node_error_per_s), high = up(first + v.node_error_per_s);
    for (std::size_t i = 1; i < h.samples.size(); ++i) {
        const auto& a = h.samples[i - 1];
        const auto& b = h.samples[i];
        const auto dt = b.time_s - a.time_s;
        const double change = up(v.slope_per_s2 * up(dt));
        const double lower = down(low - change), upper = up(high + change);
        low = std::max(lower, down(b.rate.per_s - v.node_error_per_s));
        high = std::min(upper, up(b.rate.per_s + v.node_error_per_s));
        if (low > high) return {};
        count.low = down(count.low + down(lower * down(dt)));
        count.high = up(count.high + up(upper * up(dt)));
        if (!std::isfinite(count.high)) return {};
    }
    return count;
}
} // namespace

std::expected<Coverage, Error> integrate_supported(std::span<const Piece> pieces, Window window,
                                                   double radius_m, Options options) {
    return integrate_supported(pieces, window, radius_m, options, {});
}

std::expected<Coverage, Error> integrate_supported(std::span<const Piece> pieces, Window window,
                                                   double radius_m, Options options,
                                                   std::span<const Omission> omissions) {
    if (!valid(options) || !(radius_m > 0.) || !std::isfinite(radius_m) ||
        !std::isfinite(window.end_s - window.begin_s) || !(window.begin_s < window.end_s))
        return std::unexpected(Error::invalid_input);
    double end = -std::numeric_limits<double>::infinity();
    for (const auto& piece : pieces) {
        if (!piece.path || !std::isfinite(piece.window.end_s - piece.window.begin_s) ||
            piece.window.begin_s < end || !(piece.window.begin_s < piece.window.end_s))
            return std::unexpected(Error::invalid_input);
        if (const auto& v = piece.variation;
            v && (!(v->slope_per_s2 >= 0.) || !std::isfinite(v->slope_per_s2) ||
                  !(v->node_error_per_s >= 0.) || !std::isfinite(v->node_error_per_s)))
            return std::unexpected(Error::invalid_input);
        end = piece.window.end_s;
    }
    // Reject unmatched, duplicate or partial gap claims before invoking any provider.
    auto cursor = window.begin_s;
    auto pending = omissions;
    const auto check_gap = [&](double until) {
        if (pending.empty() || pending.front().window.begin_s >= until) return true;
        const auto& claim = pending.front();
        if (cursor >= until || claim.window.begin_s != cursor || claim.window.end_s != until ||
            !(claim.upper >= 0.) || !std::isfinite(claim.upper))
            return false;
        pending = pending.subspan(1);
        return true;
    };
    for (const auto& piece : pieces) {
        if (piece.window.end_s <= window.begin_s || piece.window.begin_s >= window.end_s) continue;
        if (!check_gap(std::max(piece.window.begin_s, window.begin_s)))
            return std::unexpected(Error::invalid_input);
        cursor = std::min(piece.window.end_s, window.end_s);
    }
    if (!check_gap(window.end_s) || !pending.empty()) return std::unexpected(Error::invalid_input);
    cursor = window.begin_s;
    Coverage result;
    result.omitted_upper = 0.;
    Sum sum{};
    CountBounds combined{};
    bool complete = true, bounded = true;
    auto gap = [&](double until) {
        if (cursor < until) {
            result.cells.push_back({{cursor, until}, {}, {}, true});
            if (!omissions.empty() && omissions.front().window.begin_s == cursor) {
                const auto upper = omissions.front().upper;
                result.cells.back().omitted_upper = upper;
                if (result.omitted_upper && upper > 0.) {
                    auto& sum_upper = *result.omitted_upper;
                    sum_upper = sum_upper == 0. ? upper : up(sum_upper + upper);
                    if (!std::isfinite(sum_upper)) result.omitted_upper.reset();
                }
                omissions = omissions.subspan(1);
            } else
                result.omitted_upper.reset();
            complete = false;
        }
    };
    for (const auto& piece : pieces) {
        const Window w{std::max(piece.window.begin_s, window.begin_s),
                       std::min(piece.window.end_s, window.end_s)};
        if (!(w.begin_s < w.end_s)) continue;
        gap(w.begin_s);
        cursor = w.end_s;
        auto& cell = result.cells.emplace_back(w);
        cell.variation = piece.variation;
        auto h = integrate_piece(piece.path, w, radius_m, options, cell.work);
        options.max_samples -= cell.work.samples;
        options.max_nodes -= cell.work.nodes;
        if (!h) {
            cell.error = h.error();
            result.omitted_upper.reset();
            bounded = complete = false;
            continue;
        }
        sum.push(h->evidence.nc);
        if (piece.variation && !h->quality.underflow)
            h->quality.numerical = enclose(*h, *piece.variation);
        if (const auto& b = h->quality.numerical) {
            combined.low = down(combined.low + b->low);
            combined.high = up(combined.high + b->high);
        } else
            bounded = false;
        cell.history = std::move(*h);
    }
    gap(window.end_s);
    if (bounded && std::isfinite(combined.high) &&
        std::ranges::any_of(result.cells,
                            [](const auto& cell) { return cell.history.has_value(); }))
        result.supported_numerical = combined;
    if (complete) {
        const auto total = interpret(sum.value, options.probability);
        if (!total) return std::unexpected(Error::numerical_range);
        result.total = *total;
        result.numerical = result.supported_numerical;
    }
    return result;
}
} // namespace conjkit::rates
