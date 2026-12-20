/**
 * @file orbital_sampling.cpp
 * @brief Elliptical Kepler propagation and continuous contact over indexed joint Gaussian trials.
 * @author Watson
 */
#include <conjkit/orbital_sampling.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace conjkit::orbital_sampling {
namespace {
/// @brief Unit spacing of binary64 at one.
constexpr double eps = std::numeric_limits<double>::epsilon();
/// @brief Full revolution in radians.
constexpr double turn = 2 * std::numbers::pi;

/// @brief Check the coordinates of a Cartesian vector.
/// @param a Three real components.
/// @return True when no component is infinite or NaN.
bool finite(const Vec3& a) noexcept {
    return std::isfinite(a[0]) && std::isfinite(a[1]) && std::isfinite(a[2]);
}

/// @brief Form a Cartesian scalar product.
/// @param a First vector.
/// @param b Second vector in the same axes.
/// @return Dot product in the product of the supplied units.
double dot(const Vec3& a, const Vec3& b) noexcept {
    return std::fma(a[0], b[0], std::fma(a[1], b[1], a[2] * b[2]));
}

/// @brief Measure the Euclidean length.
/// @param a Cartesian displacement.
/// @return Length in the input units.
double norm(const Vec3& a) noexcept {
    return std::hypot(a[0], a[1], a[2]);
}

/// @brief Subtract two positions.
/// @param a First position in meters.
/// @param b Second position in meters.
/// @return Displacement from b to a in meters.
Vec3 difference(const Vec3& a, const Vec3& b) noexcept {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

/// @brief Constants for the change in eccentric anomaly from the supplied state.
struct Orbit {
    CartesianState initial; ///< Inertial SI state at time zero.
    double r0;              ///< Initial radius in meters.
    double a;               ///< Semi-major axis in meters.
    double n;               ///< Mean angular rate in radians per second.
    double c;               ///< Eccentricity times cosine of initial eccentric anomaly.
    double s;               ///< Eccentricity times sine of initial eccentric anomaly.
    double acceleration;    ///< Pericenter acceleration in m/s².
    double roundoff;        ///< Base numerical separation allowance in meters before time scaling.
};

/// @brief Resolve the ellipse and its maximum two-body acceleration.
/// @param initial Position in meters and velocity in meters per second.
/// @param mu Positive central gravitational parameter in m³/s².
/// @return Precomputed orbit or an input, unsupported orbit or arithmetic error.
std::expected<Orbit, Error> ellipse(const CartesianState& initial, double mu) noexcept {
    const auto& [r, v] = initial;
    if (!finite(r) || !finite(v) || !(mu > 0) || !std::isfinite(mu))
        return std::unexpected(Error::invalid_input);
    const double r0 = norm(r), v2 = dot(v, v);
    if (!(r0 > 0)) return std::unexpected(Error::unsupported_orbit);
    if (!std::isnormal(r0) || !std::isfinite(v2)) return std::unexpected(Error::numerical_range);
    const double inverse_a = 2. / r0 - v2 / mu;
    if (!(inverse_a > 0)) return std::unexpected(Error::unsupported_orbit);
    const double a = 1. / inverse_a;
    if (!std::isnormal(a)) return std::unexpected(Error::numerical_range);
    const double circular_speed = std::sqrt(mu / a);
    const double n = circular_speed / a;
    if (!std::isnormal(n) || !std::isnormal(circular_speed))
        return std::unexpected(Error::numerical_range);
    const double c = 1 - r0 / a, s = (dot(r, v) / a) / circular_speed;
    const double gap = 1 - std::hypot(c, s);
    if (!(gap > 128 * eps)) return std::unexpected(Error::unsupported_orbit);
    const double q = a * gap;
    if (!std::isnormal(q)) return std::unexpected(Error::numerical_range);
    const double acceleration = (mu / q) / q;
    const double roundoff = (512 * eps * a) / (gap * gap);
    if (!std::isnormal(acceleration) || !std::isnormal(roundoff))
        return std::unexpected(Error::numerical_range);
    return Orbit{initial, r0, a, n, c, s, acceleration, roundoff};
}

/// @brief Solve the monotone difference form of Kepler's equation by safeguarded Newton steps.
/// @param orbit Bound orbit constants.
/// @param mean Signed change in mean anomaly, reduced to [-π,π].
/// @return Eccentric anomaly increment in radians, or a convergence error.
std::expected<double, Error> anomaly(const Orbit& orbit, double mean) noexcept {
    // The periodic term is the difference of two eccentricity-scaled sines.
    double lo = mean - 2, hi = mean + 2, x = mean;
    for (int i = 0; i < 96; ++i) {
        const double sine = std::sin(x), half = std::sin(x * .5);
        const double versine = 2 * half * half;
        const double residual = (x - mean) - orbit.c * sine + orbit.s * versine;
        if (residual == 0) return x;
        if (residual > 0)
            hi = x;
        else
            lo = x;
        const double slope = (orbit.r0 / orbit.a) + orbit.c * versine + orbit.s * sine;
        double next = std::midpoint(lo, hi);
        if (slope > 0) {
            const double candidate = x - residual / slope;
            if (candidate == x) return x;
            if (candidate > lo && candidate < hi && i < 32) next = candidate;
        }
        if (next == lo || next == hi) return next;
        x = next;
    }
    return std::unexpected(Error::no_convergence);
}

/// @brief Recover position and velocity from the anomaly increment using Lagrange coefficients.
/// @param orbit Validated elliptic elements.
/// @param time Signed seconds from the sampling epoch.
/// @return Keplerian state in SI or a numerical failure.
std::expected<CartesianState, Error> evaluate(const Orbit& orbit, double time) noexcept {
    if (!std::isfinite(time)) return std::unexpected(Error::invalid_input);
    if (time == 0) return orbit.initial;
    const double phase = orbit.n * time;
    if (!(std::abs(phase) < 1. / eps) || !std::isnormal(phase))
        return std::unexpected(Error::numerical_range);
    const auto angle = anomaly(orbit, std::remainder(phase, turn));
    if (!angle) return std::unexpected(angle.error());
    const double sine = std::sin(*angle), half = std::sin(*angle * .5);
    const double versine = 2 * half * half;
    const double f = 1 - (orbit.a / orbit.r0) * versine;
    // Kepler's equation eliminates cancellation between elapsed time and full periods.
    const double g = ((orbit.r0 / orbit.a) * sine + orbit.s * versine) / orbit.n;
    const auto& [r, v] = orbit.initial;
    CartesianState out{};
    for (unsigned i = 0; i < 3; ++i)
        out.position_m[i] = std::fma(f, r[i], g * v[i]);
    const double radius = norm(out.position_m);
    if (!std::isnormal(radius)) return std::unexpected(Error::numerical_range);
    const double fdot = -orbit.n * (orbit.a / orbit.r0) * (orbit.a / radius) * sine;
    const double gdot = 1 - (orbit.a / radius) * versine;
    for (unsigned i = 0; i < 3; ++i)
        out.velocity_mps[i] = std::fma(fdot, r[i], gdot * v[i]);
    if (!finite(out.velocity_mps)) return std::unexpected(Error::numerical_range);
    return out;
}

} // namespace

std::expected<void, Error> validate(const Window& w) noexcept {
    if (!(w.mu_m3_s2 > 0 && w.radius_m > 0 && w.guard_m >= 0 && w.end_s >= w.begin_s) ||
        !std::isfinite(w.mu_m3_s2) || !std::isfinite(w.radius_m) || !std::isfinite(w.guard_m) ||
        !std::isfinite(w.end_s - w.begin_s) || w.max_intervals == 0)
        return std::unexpected(Error::invalid_input);
    if (w.max_intervals > 65535) return std::unexpected(Error::work_limit);
    return {};
}

namespace {
/// @brief Compute the true minimum on the straight chord joining two relative states.
/// @param left Relative position at the interval start in meters.
/// @param right Relative position at its end in meters.
/// @return Chord distance in meters, or a range failure.
std::expected<double, Error> chord(const Vec3& left, const Vec3& right) noexcept {
    const Vec3 step = difference(right, left);
    const double length = norm(step);
    if (!std::isfinite(length)) return std::unexpected(Error::numerical_range);
    if (length == 0.) return norm(left);
    if (!std::isnormal(length)) return std::unexpected(Error::numerical_range);
    Vec3 direction{};
    for (unsigned i = 0; i < 3; ++i)
        direction[i] = step[i] / length;
    const double displacement = std::clamp(-dot(left, direction), 0., length);
    Vec3 nearest{};
    for (unsigned i = 0; i < 3; ++i)
        nearest[i] = std::fma(displacement, direction[i], left[i]);
    const double d = norm(nearest);
    if (!std::isfinite(d)) return std::unexpected(Error::numerical_range);
    return d;
}

/// @brief One not-yet-resolved interval of the continuous encounter search.
struct Interval {
    double begin; ///< Initial time in seconds.
    double end;   ///< Final time in seconds.
    Vec3 left;    ///< Relative position at begin in meters.
    Vec3 right;   ///< Relative position at end in meters.
};

/// @brief Evaluate secondary minus primary position at a common time.
/// @param a Primary ellipse.
/// @param b Secondary ellipse.
/// @param t Elapsed time in seconds.
/// @return Relative position in meters, or an orbit evaluation failure.
std::expected<Vec3, Error> separation(const Orbit& a, const Orbit& b, double t) noexcept {
    auto first = evaluate(a, t);
    if (!first) return std::unexpected(first.error());
    auto second = evaluate(b, t);
    if (!second) return std::unexpected(second.error());
    const auto delta = difference(second->position_m, first->position_m);
    if (!std::isfinite(norm(delta))) return std::unexpected(Error::numerical_range);
    return delta;
}

/// @brief Generate a Philox4x32-10 block for an indexed pair of Gaussian coordinates.
/// @param seed Fixed 64-bit study key.
/// @param index Zero-based global trial index.
/// @param lane Counter lane, from one through six for orbital trials.
/// @return Four deterministic 32-bit words.
constexpr std::array<std::uint32_t, 4> random_block(std::uint64_t seed, std::uint64_t index,
                                                    std::uint32_t lane) noexcept {
    using Word = std::uint32_t;
    Word k = static_cast<Word>(seed), l = static_cast<Word>(seed >> 32);
    std::array<Word, 4> x{static_cast<Word>(index), static_cast<Word>(index >> 32), lane, 0};
    for (int round = 0; round < 10; ++round) {
        const std::uint64_t u = x[0] * 0xd2511f53ULL, v = x[2] * 0xcd9e8d57ULL;
        x = {static_cast<Word>(v >> 32) ^ x[1] ^ k, static_cast<Word>(v),
             static_cast<Word>(u >> 32) ^ x[3] ^ l, static_cast<Word>(u)};
        k += 0x9e3779b9U;
        l += 0xbb67ae85U;
    }
    return x;
}
static_assert(random_block(0, 0, 0) ==
              std::array{0x6627e8d5U, 0xe169c58dU, 0xbc57ac4cU, 0x9b00dbd8U});

/// @brief Convert 64 random bits to a midpoint on the open unit interval.
/// @param high Most significant word.
/// @param low Least significant word.
/// @return One of 2^52 equiprobable representable midpoints.
double midpoint_uniform(std::uint32_t high, std::uint32_t low) noexcept {
    const std::uint64_t bits = (std::uint64_t{high} << 32) | low;
    return (static_cast<double>(bits >> 12) + .5) * 0x1p-52;
}

} // namespace

std::expected<void, Error> validate(const Study& study) noexcept {
    auto window = validate(study.window);
    if (!window) return window;
    if (study.trials > sampling::max_trials) return std::unexpected(Error::work_limit);
    if (!study.trials || !(study.confidence > 0 && study.confidence < 1) ||
        !std::isnormal(study.confidence))
        return std::unexpected(Error::invalid_input);
    for (const auto& state : study.nominal)
        if (!finite(state.position_m) || !finite(state.velocity_mps))
            return std::unexpected(Error::invalid_input);
    for (const auto& row : study.factor)
        for (const double x : row)
            if (!std::isfinite(x)) return std::unexpected(Error::invalid_input);
    return {};
}

namespace {
/// @brief Apply a joint Gaussian perturbation without changing the time origin.
/// @param study Validated plan.
/// @param trial Global trial counter.
/// @return Sampled pair or loss of a required displacement.
std::expected<Pair, Error> perturb(const Study& study, std::uint64_t trial) noexcept {
    std::array<double, 12> z{};
    for (unsigned i = 0; i < 6; ++i) {
        const auto words = random_block(study.seed, trial, i + 1);
        const double r = std::sqrt(-2 * std::log(midpoint_uniform(words[0], words[1])));
        const double angle = turn * midpoint_uniform(words[2], words[3]);
        z[2 * i] = r * std::cos(angle);
        z[2 * i + 1] = r * std::sin(angle);
    }
    Pair result = study.nominal;
    for (unsigned i = 0; i < 12; ++i) {
        auto& state = result[i / 6];
        auto& x = (i % 6 < 3 ? state.position_m : state.velocity_mps)[i % 3];
        double displacement = 0.;
        for (unsigned j = 0; j < 12; ++j)
            displacement = std::fma(study.factor[i][j], z[j], displacement);
        const double before = x;
        x += displacement;
        if (!std::isfinite(x) || (displacement != 0 && x == before))
            return std::unexpected(Error::numerical_range);
    }
    return result;
}

} // namespace

bool same(const Study& a, const Study& b) noexcept {
    for (unsigned i = 0; i < 2; ++i) {
        if (a.nominal[i].position_m != b.nominal[i].position_m ||
            a.nominal[i].velocity_mps != b.nominal[i].velocity_mps)
            return false;
    }
    const auto& x = a.window;
    const auto& y = b.window;
    return x.mu_m3_s2 == y.mu_m3_s2 && x.begin_s == y.begin_s && x.end_s == y.end_s &&
           x.radius_m == y.radius_m && x.guard_m == y.guard_m &&
           x.max_intervals == y.max_intervals && a.factor == b.factor && a.seed == b.seed &&
           a.trials == b.trials && a.confidence == b.confidence;
}

std::expected<Matrix, Error> cholesky(const Matrix& covariance) noexcept {
    Matrix result{};
    std::array<double, 12> sigma{};
    for (unsigned i = 0; i < 12; ++i) {
        if (!(covariance[i][i] > 0) || !std::isfinite(covariance[i][i]))
            return std::unexpected(Error::covariance);
        sigma[i] = std::sqrt(covariance[i][i]);
        for (unsigned j = 0; j <= i; ++j) {
            const double entry = covariance[i][j];
            if (entry != covariance[j][i] || !std::isfinite(entry))
                return std::unexpected(Error::covariance);
            double residual = entry / sigma[i] / sigma[j];
            if (!std::isfinite(residual) || (entry != 0 && residual == 0))
                return std::unexpected(Error::numerical_range);
            if (i != j && std::abs(residual) >= 1.) return std::unexpected(Error::covariance);
            for (unsigned k = 0; k < j; ++k)
                residual = std::fma(-result[i][k], result[j][k], residual);
            if (i == j) {
                if (!(residual > 128 * eps)) return std::unexpected(Error::covariance);
                result[i][j] = std::sqrt(residual);
            } else {
                result[i][j] = residual / result[j][j];
            }
        }
    }
    for (unsigned i = 0; i < 12; ++i) {
        for (auto& value : result[i]) {
            const double scaled = value * sigma[i];
            if (!std::isfinite(scaled) || (value != 0 && scaled == 0))
                return std::unexpected(Error::numerical_range);
            value = scaled;
        }
    }
    return result;
}

std::expected<CartesianState, Error> propagate(const CartesianState& initial, double mu_m3_s2,
                                               double elapsed_s) noexcept {
    const auto orbit = ellipse(initial, mu_m3_s2);
    if (!orbit) return std::unexpected(orbit.error());
    return evaluate(*orbit, elapsed_s);
}

std::expected<Contact, Error> contact(const Pair& initial, const Window& window) noexcept {
    const auto valid = validate(window);
    if (!valid) return std::unexpected(valid.error());
    const auto a = ellipse(initial[0], window.mu_m3_s2);
    const auto b = ellipse(initial[1], window.mu_m3_s2);
    if (!a || !b) return std::unexpected(!a ? a.error() : b.error());
    const double time = std::max(std::abs(window.begin_s), std::abs(window.end_s));
    const double guard =
        window.guard_m + a->roundoff * (1 + a->n * time) + b->roundoff * (1 + b->n * time);
    const double acceleration = a->acceleration + b->acceleration;
    if (!std::isfinite(guard) || !std::isfinite(acceleration))
        return std::unexpected(Error::numerical_range);
    const auto left = separation(*a, *b, window.begin_s);
    const auto right = separation(*a, *b, window.end_s);
    if (!left || !right) return std::unexpected(!left ? left.error() : right.error());
    std::array<Interval, 64> stack;
    unsigned pending = 1;
    std::uint32_t used = 0;
    stack[0] = {window.begin_s, window.end_s, *left, *right};
    while (pending) {
        if (used == window.max_intervals) return std::unexpected(Error::unresolved_contact);
        ++used;
        const auto node = stack[--pending];
        if (std::min(norm(node.left), norm(node.right)) + guard <= window.radius_m)
            return Contact{true, used};
        const auto distance = chord(node.left, node.right);
        if (!distance) return std::unexpected(distance.error());
        // In exact arithmetic the maximum linear-interpolation error for a
        // twice differentiable vector is sup(norm(r'')) times width² / 8.
        const double width = node.end - node.begin;
        const double sag = (.125 * acceleration * width) * width;
        if (!std::isfinite(sag)) return std::unexpected(Error::numerical_range);
        const double margin = guard + sag;
        if (*distance - margin > window.radius_m) continue;
        if (*distance + margin <= window.radius_m) return Contact{true, used};
        const double middle = std::midpoint(node.begin, node.end);
        if (middle == node.begin || middle == node.end || pending + 2 > stack.size())
            return std::unexpected(Error::unresolved_contact);
        const auto mid = separation(*a, *b, middle);
        if (!mid) return std::unexpected(mid.error());
        if (norm(*mid) + guard <= window.radius_m) return Contact{true, used};
        stack[pending++] = {middle, node.end, *mid, node.right};
        stack[pending++] = {node.begin, middle, node.left, *mid};
    }
    return Contact{false, used};
}

std::expected<Pair, Error> draw(const Study& study, std::uint64_t trial) noexcept {
    const auto valid = validate(study);
    if (!valid) return std::unexpected(valid.error());
    if (trial >= study.trials) return std::unexpected(Error::invalid_input);
    return perturb(study, trial);
}

std::expected<Shard, Failure> sample(const Study& study, std::uint64_t first,
                                     std::uint64_t count) noexcept {
    const auto valid = validate(study);
    if (!valid) return std::unexpected(Failure{valid.error(), {}});
    if (count > sampling::max_shard_trials) return std::unexpected(Failure{Error::work_limit, {}});
    if (first >= study.trials || !count || count > study.trials - first)
        return std::unexpected(Failure{Error::invalid_input, {}});
    std::uint64_t hits = 0;
    for (auto i = first; i < first + count; ++i) {
        const auto pair = perturb(study, i);
        if (!pair) return std::unexpected(Failure{pair.error(), i});
        const auto event = contact(*pair, study.window);
        if (!event) return std::unexpected(Failure{event.error(), i});
        hits += event->hit;
    }
    return Shard{study, first, count, hits};
}

std::expected<Estimate, Failure> aggregate(const Study& study,
                                           std::span<const Shard> shards) noexcept {
    const auto valid = validate(study);
    if (!valid) return std::unexpected(Failure{valid.error(), {}});
    sampling::Counts counts{};
    for (const auto& shard : shards) {
        if (!same(study, shard.study)) return std::unexpected(Failure{Error::mixed_study, {}});
        if (shard.first != counts.trials || !shard.count ||
            shard.count > sampling::max_shard_trials ||
            shard.count > study.trials - counts.trials || shard.hits > shard.count)
            return std::unexpected(Failure{Error::incomplete, {}});
        counts.trials += shard.count;
        counts.hits += shard.hits;
    }
    if (counts.trials != study.trials) return std::unexpected(Failure{Error::incomplete, {}});
    const auto limits = sampling::clopper_pearson(counts, study.confidence);
    if (!limits) return std::unexpected(Failure{limits.error(), {}});
    return Estimate{counts, static_cast<double>(counts.hits) / static_cast<double>(counts.trials),
                    *limits};
}
} // namespace conjkit::orbital_sampling
