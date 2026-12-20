/**
 * @file credibility.cpp
 * @brief Solve Gaussian credibility objectives using a secular equation and adaptive triangles.
 * @author Watson
 */
#include <conjkit/credibility.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>

namespace conjkit::credibility {
namespace {
/// @brief Positive unbounded objective for an inadmissible outward direction.
constexpr double infinity = std::numeric_limits<double>::infinity();
/// @brief Local plane coordinate pair.
using Pair = std::array<double, 2>;

/**
 * @brief Retain the small excess of squared distance over squared radius near contact.
 * @param x First mean component.
 * @param y Second mean component.
 * @param distance Rounded norm, within a factor of two of the radius.
 * @param radius Positive radius.
 * @return Squared excess divided by the squared rounded norm.
 */
double excess(double x, double y, double distance, double radius) noexcept {
    const double scale = std::scalbn(1., std::ilogb(distance));
    x /= scale;
    y /= scale;
    const double r = radius / scale, d = distance / scale;
    const double xx = x * x, yy = y * y, rr = r * r;
    const double sum = xx + yy;
    const double lost = xx >= yy ? (xx - sum) + yy : (yy - sum) + xx;
    const double residual = std::fma(x, x, -xx) + std::fma(y, y, -yy) - std::fma(r, r, -rr);
    return ((sum - rr) + (lost + residual)) / (d * d);
}

/**
 * @brief Solve the shifted two-dimensional positive definite system.
 * @param mean Position mean divided by its length.
 * @param a Normalized first variance.
 * @param b Normalized cross covariance.
 * @param c Normalized second variance.
 * @param determinant Normalized covariance determinant.
 * @param shift Nonnegative scaled Lagrange multiplier.
 * @return Normalized position at this multiplier.
 */
Pair shifted(Pair mean, double a, double b, double c, double determinant, double shift) noexcept {
    const auto [x, y] = mean;
    const double p = std::fma(c, x, -b * y), q = std::fma(a, y, -b * x);
    if (shift <= 1.) {
        const double denominator = 1 + shift * (a + c + shift * determinant);
        return {(x + shift * p) / denominator, (y + shift * q) / denominator};
    }
    const double t = 1 / shift;
    const double denominator = determinant + t * (a + c + t);
    return {t * (t * x + p) / denominator, t * (t * y + q) / denominator};
}

/**
 * @brief Map a squared Mahalanobis objective to Gaussian credibility.
 * @param distance Nonnegative squared objective.
 * @return Finite normal score in the open-closed interval (0,1] or failure.
 */
std::expected<double, Error> score(double distance) noexcept {
    const double uc = std::exp(-.5 * distance);
    if (!(distance >= 0) || !std::isnormal(uc)) return std::unexpected(Error::numerical_range);
    return uc;
}

/**
 * @brief Compute a three-dimensional inner product.
 * @param a First vector.
 * @param b Second vector.
 * @return Scalar product.
 */
double dot(Vec3 a, Vec3 b) noexcept {
    return std::fma(a[0], b[0], std::fma(a[1], b[1], a[2] * b[2]));
}

/**
 * @brief Compute the length of a vector.
 * @param x Cartesian components.
 * @return Euclidean norm.
 */
double length(Vec3 x) noexcept {
    return std::hypot(x[0], x[1], x[2]);
}

/**
 * @brief Add a scaled vector to another vector.
 * @param x Starting vector.
 * @param a Scalar multiplier.
 * @param y Increment direction.
 * @return x plus a times y.
 */
Vec3 shift(Vec3 x, double a, Vec3 y) noexcept {
    for (int i = 0; i < 3; ++i)
        x[i] = std::fma(a, y[i], x[i]);
    return x;
}

/**
 * @brief Project a vector onto the tangent plane.
 * @param x Ambient vector.
 * @param n Unit normal.
 * @return Tangential component of x.
 */
Vec3 tangent(Vec3 x, Vec3 n) noexcept {
    return shift(x, -dot(x, n), n);
}

/**
 * @brief Normalize a nonzero direction.
 * @param x Vector to normalize.
 * @return Unit vector along x.
 */
Vec3 unit(Vec3 x) noexcept {
    const double norm = length(x);
    for (auto& v : x)
        v /= norm;
    return x;
}

/**
 * @brief Multiply a matrix by a vector.
 * @param a Matrix in row order.
 * @param x Input vector.
 * @return Product components.
 */
Vec3 multiply(const Covariance3& a, Vec3 x) noexcept {
    return {dot(a[0], x), dot(a[1], x), dot(a[2], x)};
}

/**
 * @brief Transpose a matrix.
 * @param a Matrix to transpose.
 * @return Transposed matrix.
 */
Covariance3 transpose(Covariance3 a) noexcept {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < i; ++j)
            std::swap(a[i][j], a[j][i]);
    return a;
}

/**
 * @brief Compute a matrix product.
 * @param a Left factor.
 * @param b Right factor.
 * @return Product in row order.
 */
Covariance3 product(Covariance3 a, Covariance3 b) noexcept {
    const auto columns = transpose(b);
    for (auto& row : a)
        row = multiply(columns, row);
    return a;
}

/**
 * @brief Invert a validated position Cholesky factor.
 * @param a Positive definite covariance checked by rates::condition.
 * @return Matrix W satisfying W A W^T = I.
 */
Covariance3 whiten(const Covariance3& a) noexcept {
    Covariance3 l{}, w{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j <= i; ++j) {
            double x = a[i][j];
            for (int k = 0; k < j; ++k)
                x = std::fma(-l[i][k], l[j][k], x);
            l[i][j] = i == j ? std::sqrt(x) : x / l[j][j];
        }
        for (int j = 0; j <= i; ++j) {
            double x = i == j ? 1. : 0.;
            for (int k = j; k < i; ++k)
                x = std::fma(-l[i][k], w[k][j], x);
            w[i][j] = x / l[i][i];
        }
    }
    return w;
}

/// @brief Value and derivatives of one quadratic function of the surface normal.
struct Quadratic {
    double value;       ///< Value at the cap center.
    Vec3 gradient;      ///< Euclidean gradient at the center.
    Covariance3 matrix; ///< Symmetric half Hessian.

    /**
     * @brief Add another quadratic scaled by a scalar.
     * @param scale Scalar multiplier.
     * @param other Quadratic to add.
     */
    void add(double scale, const Quadratic& other) noexcept {
        value = std::fma(scale, other.value, value);
        gradient = shift(gradient, scale, other.gradient);
        for (int i = 0; i < 3; ++i)
            matrix[i] = shift(matrix[i], scale, other.matrix[i]);
    }

    /**
     * @brief Bound the quadratic from below on a spherical cap using the tangent gradient.
     * @param n Unit cap center.
     * @param width Maximum chord distance to any point on the cap.
     * @return Numerical lower estimate, including a floating-point allowance.
     */
    double lower(Vec3 n, double width) const noexcept {
        double eigen = infinity, scale = std::abs(value) + length(gradient);
        for (int i = 0; i < 3; ++i) {
            double bound = matrix[i][i];
            for (int j = 0; j < 3; ++j)
                if (j != i) bound -= std::abs(matrix[i][j]);
            eigen = std::min(eigen, bound);
            scale += length(matrix[i]);
        }
        // For unit n and n+d, n.d = -|d|^2/2. Keep the exact radial
        // component and bound the tangential linear term by Cauchy-Schwarz.
        const auto curvature = std::min(0., eigen - .5 * dot(n, gradient));
        return value - width * length(tangent(gradient, n)) + width * width * curvature -
               128 * std::numeric_limits<double>::epsilon() * (1 + scale);
    }
};

/// @brief Objective terms at one candidate outward unit normal.
struct Terms {
    Quadratic position; ///< Position-only Mahalanobis distance squared.
    Quadratic radial;   ///< Conditional mean radial velocity.
    Quadratic variance; ///< Conditional radial velocity variance.

    /**
     * @brief Obtain a quadratic minorant of the effective objective.
     * @param dual Nonnegative dual variable for the one-sided speed penalty.
     * @return Position quadratic plus twice dual times speed minus squared dual times variance.
     */
    Quadratic minorant(double dual) const noexcept {
        auto q = position;
        q.add(2 * dual, radial);
        q.add(-dual * dual, variance);
        return q;
    }
};

/// @brief Cartesian representation of the conditioned objective on a unit sphere.
struct Model {
    Covariance3 sphere{};          ///< Radius times inverse position Cholesky factor.
    Covariance3 position_metric{}; ///< Squared Mahalanobis metric on unit normals.
    Vec3 offset{};                 ///< Whitened positive position mean.
    Vec3 velocity{};               ///< Conditional velocity at zero position.
    Covariance3 change{};          ///< Variation of conditional velocity over the sphere.
    Covariance3 residual{};        ///< Conditional velocity covariance.
    bool deterministic{};          ///< Conditional radial speed has no dispersion.

    /**
     * @brief Form the three quadratic functions and gradients at a unit normal.
     * @param n Candidate outward normal.
     * @return Position, radial speed and radial variance terms.
     */
    Terms terms(Vec3 n) const noexcept {
        const auto z = shift(multiply(sphere, n), -1., offset);
        const auto velocity_at = shift(velocity, 1., multiply(change, n));
        const auto variance_at = multiply(residual, n);
        const auto vg = shift(velocity_at, 1., multiply(transpose(change), n));
        auto symmetric = change;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < i; ++j)
                symmetric[i][j] = symmetric[j][i] = std::midpoint(change[i][j], change[j][i]);
        return {{dot(z, z), shift({}, 2., multiply(transpose(sphere), z)), position_metric},
                {dot(n, velocity_at), vg, symmetric},
                {dot(n, variance_at), shift({}, 2., variance_at), residual}};
    }
};

/// @brief Triangular patch of the unit sphere with a deterministic refinement key.
struct Cell {
    Vec3 a;          ///< First unit vertex.
    Vec3 b;          ///< Second unit vertex.
    Vec3 c;          ///< Third unit vertex.
    double lower;    ///< Numerical lower estimate over the patch.
    std::size_t key; ///< Insertion order for tied estimates.

    /**
     * @brief Prioritize the smallest lower estimate, then first insertion.
     * @param other Competing triangle.
     * @return True for the lower-priority triangle.
     */
    bool operator<(const Cell& other) const noexcept {
        return lower == other.lower ? key > other.key : lower > other.lower;
    }
};

/// @brief Best-first spherical search state.
struct Search {
    Model model;                         ///< Prepared Gaussian terms.
    Spatial best{};                      ///< Best feasible point and its diagnostics.
    std::priority_queue<Cell> pending{}; ///< Unresolved patches ordered by lower estimate.
    bool invalid{};                      ///< Numerical arithmetic loss detected.

    /**
     * @brief Retain an admissible point if it improves the current objective.
     * @param n Outward unit normal.
     * @param terms Evaluated objective terms.
     */
    void consider(Vec3 n, const Terms& terms) noexcept {
        const auto radial = terms.radial.value;
        const auto variance = terms.variance.value;
        if (!std::isfinite(radial) || !std::isfinite(variance) ||
            !std::isfinite(terms.position.value) || (!model.deterministic && !(variance > 0))) {
            invalid = true;
            return;
        }
        if (radial > 0 && model.deterministic) return;
        const double penalty = radial > 0 ? radial * (radial / variance) : 0.;
        const double objective = terms.position.value + penalty;
        if (!std::isfinite(objective)) {
            invalid = true;
            return;
        }
        if (objective < best.minimum_squared) {
            best.minimum_squared = objective;
            best.normal = n;
            best.position_squared = terms.position.value;
            best.velocity_penalty = penalty;
        }
    }

    /**
     * @brief Bound one spherical triangle using a containing cap and dual minorants.
     * @param a First vertex.
     * @param b Second vertex.
     * @param c Third vertex.
     */
    void insert(Vec3 a, Vec3 b, Vec3 c) {
        ++best.cells;
        const auto n = unit(shift(shift(a, 1., b), 1., c));
        const double width = std::max(
            {length(shift(n, -1., a)), length(shift(n, -1., b)), length(shift(n, -1., c))});
        const auto terms = model.terms(n);
        consider(n, terms);
        if (invalid || (model.deterministic && terms.radial.lower(n, width) > 0)) return;
        double bound = terms.position.lower(n, width);
        // The first dual equals the objective at the center. The second
        // can better track a constrained minimum near the incoming limb.
        if (!model.deterministic && terms.radial.value > 0) {
            const double t = terms.radial.value / terms.variance.value;
            bound = std::max(bound, terms.minorant(t).lower(n, width));
        }
        const auto g = tangent(terms.radial.gradient, n);
        const double gg = dot(g, g);
        if (gg > 0) {
            const double t = -.5 * dot(g, tangent(terms.position.gradient, n)) / gg;
            if (t > 0 && std::isfinite(t * t))
                bound = std::max(bound, terms.minorant(t).lower(n, width));
        }
        if (!std::isfinite(bound))
            invalid = true;
        else if (bound < best.minimum_squared)
            pending.push({a, b, c, bound, best.cells});
    }

    /// @brief Improve a feasible normal by bounded descent in its tangent plane.
    void polish() noexcept {
        double step = .5;
        for (int i = 0; i < 64 && step > 1e-12; ++i) {
            const auto terms = model.terms(best.normal);
            const double t =
                terms.radial.value > 0 ? terms.radial.value / terms.variance.value : 0.;
            const auto g = tangent(terms.minorant(t).gradient, best.normal);
            if (!(length(g) > 1e-14)) break;
            const auto trial = unit(shift(best.normal, -step, unit(g)));
            const auto before = best.minimum_squared;
            consider(trial, model.terms(trial));
            if (best.minimum_squared >= before) step *= .5;
        }
    }
};

/**
 * @brief Prepare and solve one conditioned spherical objective.
 * @param input Conditional Gaussian or upstream state fault.
 * @param radius Sphere radius in meters.
 * @param options Numerical tolerances and work caps.
 * @return Credibility and numerical search diagnostics or an explicit failure.
 */
std::expected<Spatial, Error> solve(const std::expected<rates::Flow, rates::Error>& input,
                                    double radius, Options options) {
    if (!input) {
        if (input.error() == rates::Error::covariance) return std::unexpected(Error::covariance);
        if (input.error() == rates::Error::invalid_input)
            return std::unexpected(Error::invalid_input);
        return std::unexpected(Error::numerical_range);
    }
    if (!std::isfinite(radius) || radius <= 0 ||
        !(options.tolerance > 0 && options.tolerance < 1) || options.max_cells < 8 ||
        options.max_cells > 1'000'000)
        return std::unexpected(Error::invalid_input);
    const auto& flow = *input;
    Model model{};
    model.residual = flow.residual_m2ps2;
    model.deterministic = model.residual == Covariance3{};
    if (!model.deterministic && !rates::condition({{}, model.residual}))
        return std::unexpected(Error::covariance);
    const auto w = whiten(flow.position_m2);
    const auto loading = product(flow.velocity_position_m2ps, transpose(w));
    model.offset = multiply(w, flow.mean.position_m);
    model.velocity = shift(flow.mean.velocity_mps, -1., multiply(loading, model.offset));
    for (int i = 0; i < 3; ++i)
        model.sphere[i] = shift({}, radius, w[i]);
    model.change = product(loading, model.sphere);
    model.position_metric = product(transpose(model.sphere), model.sphere);
    Search search{model};
    search.best.minimum_squared = infinity;
    for (int i = 0; i < 3; ++i)
        for (double sign : {-1., 1.}) {
            Vec3 n{};
            n[i] = sign;
            search.consider(n, model.terms(n));
        }
    for (double x : {-1., 1.})
        for (double y : {-1., 1.})
            for (double z : {-1., 1.})
                search.insert({x, 0, 0}, {0, y, 0}, {0, 0, z});
    if (std::isfinite(search.best.minimum_squared)) search.polish();
    while (!search.invalid && !search.pending.empty()) {
        const auto next = search.pending.top();
        if (search.best.minimum_squared - next.lower <= options.tolerance) break;
        if (search.best.cells > options.max_cells - 4)
            return std::unexpected(Error::no_convergence);
        search.pending.pop();
        const auto ab = unit(shift(next.a, 1., next.b));
        const auto bc = unit(shift(next.b, 1., next.c));
        const auto ca = unit(shift(next.c, 1., next.a));
        search.insert(next.a, ab, ca);
        search.insert(next.b, bc, ab);
        search.insert(next.c, ca, bc);
        search.insert(ab, bc, ca);
    }
    if (search.invalid) return std::unexpected(Error::numerical_range);
    auto& result = search.best;
    if (!std::isfinite(result.minimum_squared)) return std::unexpected(Error::no_direction);
    result.residual = search.pending.empty()
                          ? 0.
                          : std::max(0., result.minimum_squared - search.pending.top().lower);
    const auto uc = score(result.minimum_squared);
    if (!uc) return std::unexpected(uc.error());
    result.uc = *uc;
    return result;
}

/**
 * @brief Evaluate an ordered series and retain the first maximum.
 * @tparam Time Callback that supplies the time offset for an index.
 * @tparam At Callback that computes one conditional distribution.
 * @param count Number of requested samples.
 * @param time Time accessor in seconds.
 * @param at State provider.
 * @param radius Hard-body radius in meters.
 * @param options Per-sample search controls and series budget.
 * @return Complete series or a typed error without partial evidence.
 */
template <class Time, class At>
std::expected<Series, Error> sequence(std::size_t count, Time time, At at, double radius,
                                      Options options) {
    if (!count) return std::unexpected(Error::invalid_input);
    if (count > options.max_samples ||
        (options.max_cells && count > std::numeric_limits<std::size_t>::max() / options.max_cells))
        return std::unexpected(Error::sample_limit);
    for (std::size_t i = 0; i < count; ++i)
        if (!std::isfinite(time(i)) || (i && time(i) <= time(i - 1)))
            return std::unexpected(Error::invalid_input);
    Series series{};
    for (std::size_t i = 0; i < count; ++i) {
        const auto sample = solve(at(i), radius, options);
        if (!sample) return std::unexpected(sample.error());
        series.times_s.push_back(time(i));
        series.samples.push_back(*sample);
        series.cells += sample->cells;
        if (sample->uc > series.max_uc) {
            series.max_uc = sample->uc;
            series.time_s = time(i);
            series.peak_index = i;
        }
    }
    return series;
}
} // namespace

/// @brief Solve the radial constraint using monotonicity of the shifted system.
std::expected<Planar, Error> disk(pc::Plane plane, double radius_m,
                                  unsigned max_iterations) noexcept {
    const auto [x, y] = plane.mean_m;
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(radius_m) || radius_m <= 0 ||
        !std::isfinite(plane.xx_m2) || !std::isfinite(plane.xy_m2) || !std::isfinite(plane.yy_m2) ||
        !max_iterations || max_iterations > 256)
        return std::unexpected(Error::invalid_input);
    const double largest = std::max(plane.xx_m2, plane.yy_m2);
    if (!(plane.xx_m2 > 0 && plane.yy_m2 > 0) || std::abs(plane.xy_m2) > largest)
        return std::unexpected(Error::covariance);
    const double scale = std::scalbn(1., std::ilogb(largest));
    const double a = plane.xx_m2 / scale, b = plane.xy_m2 / scale, c = plane.yy_m2 / scale;
    const double bb = b * b;
    const double det = std::fma(a, c, -bb) + std::fma(-b, b, bb);
    const double major = (a + c + std::hypot(a - c, 2 * b)) / 2;
    const double minor = det / major;
    if (!(minor > 1.e-10 * major)) return std::unexpected(Error::covariance);
    const double distance = std::hypot(x, y);
    if (!std::isfinite(distance)) return std::unexpected(Error::numerical_range);
    if (distance == 0 || distance < .5 * radius_m) return Planar{1., 0., {x, y}, 0., 0};
    const double target = radius_m / distance;
    const double deficit = target > .5 ? excess(x, y, distance, radius_m) : 1. - target * target;
    if (deficit <= 0) return Planar{1., 0., {x, y}, 0., 0};
    if (!(target > 0)) return std::unexpected(Error::numerical_range);
    const Pair normalized{x / distance, y / distance};
    double lo = 0., hi = (2 * deficit / target) / (1 + target) / minor;
    if (!std::isfinite(hi)) return std::unexpected(Error::numerical_range);
    for (unsigned i = 1; i <= max_iterations; ++i) {
        const double q = std::midpoint(lo, hi);
        const auto p = shifted(normalized, a, b, c, det, q);
        const double r = std::hypot(p[0], p[1]);
        // Near tangency, subtracting nearly equal radii loses precision.
        // Use normalized - p = q A p to factor the change in squared radius.
        const double reduction = q * (std::fma(a, p[0], b * p[1]) * (normalized[0] + p[0]) +
                                      std::fma(c, p[1], b * p[0]) * (normalized[1] + p[1]));
        if (deficit < .5 ? reduction < deficit : r > target)
            lo = q;
        else
            hi = q;
        if (hi - lo > 8 * std::numeric_limits<double>::epsilon() * hi) continue;
        const double residual = std::abs(r / target - 1);
        if (!(residual < 1.e-10)) return std::unexpected(Error::no_convergence);
        // The Lagrange equation gives mean-p=q*A*p, so the squared
        // Mahalanobis cost is q^2 p^T A p in normalized coordinates.
        const double u = q * p[0], v = q * p[1];
        const double metric =
            a >= c ? std::hypot(std::fma(a, u, b * v), std::sqrt(det) * v) / std::sqrt(a)
                   : std::hypot(std::fma(c, v, b * u), std::sqrt(det) * u) / std::sqrt(c);
        const double md = metric * (distance / std::sqrt(scale));
        const auto uc = score(md * md);
        if (!uc) return std::unexpected(uc.error());
        return Planar{*uc, md * md, {p[0] * distance, p[1] * distance}, residual, i};
    }
    return std::unexpected(Error::no_convergence);
}

/// @brief Validate the supplied joint distribution before searching its sphere.
std::expected<Spatial, Error> sphere(rates::Gaussian state, double radius_m, Options options) {
    return solve(rates::condition(state), radius_m, options);
}

/// @brief Evaluate every supplied sample with no skipped failure.
std::expected<Series, Error> maximum(std::span<const Sample> samples, double radius_m,
                                     Options options) {
    return sequence(
        samples.size(), [&](std::size_t i) { return samples[i].time_s; },
        [&](std::size_t i) { return rates::condition(samples[i].state); }, radius_m, options);
}

/// @brief Propagate the arc at every requested sample time.
std::expected<Series, Error> maximum(const rates::Arc& arc, std::span<const double> times_s,
                                     double radius_m, Options options) {
    return sequence(
        times_s.size(), [&](std::size_t i) { return times_s[i]; },
        [&](std::size_t i) { return rates::state_at(arc, times_s[i]); }, radius_m, options);
}

std::expected<Peak, Error> peak(const Path& path, std::span<const double> times, double radius_m,
                                PeakOptions options) {
    if (!path || times.size() < 2 || !(options.time_tolerance_s > 0) ||
        !std::isfinite(options.time_tolerance_s))
        return std::unexpected(Error::invalid_input);
    const auto budget = options.spatial.max_samples;
    if (times.size() > budget ||
        (options.spatial.max_cells &&
         budget > std::numeric_limits<std::size_t>::max() / options.spatial.max_cells))
        return std::unexpected(Error::sample_limit);
    for (std::size_t i = 0; i < times.size(); ++i)
        if (!std::isfinite(times[i]) || (i && !(times[i - 1] < times[i])))
            return std::unexpected(Error::invalid_input);
    Peak result{};
    auto probe = [&](double time) -> std::expected<Spatial, Error> {
        if (result.evaluations >= budget) return std::unexpected(Error::sample_limit);
        const auto state = path(time);
        if (!state) return std::unexpected(state.error());
        const auto q = sphere(*state, radius_m, options.spatial);
        if (!q) return std::unexpected(q.error());
        if (!result.evaluations || q->minimum_squared < result.sample.minimum_squared ||
            (q->minimum_squared == result.sample.minimum_squared && time < result.time_s)) {
            result.sample = *q;
            result.time_s = time;
        }
        ++result.evaluations;
        result.cells += q->cells;
        return q;
    };
    auto& grid = result.grid;
    for (auto t : times) {
        const auto q = probe(t);
        if (!q) return std::unexpected(q.error());
        if (grid.samples.empty() ||
            q->minimum_squared < grid.samples[grid.peak_index].minimum_squared) {
            grid.peak_index = grid.samples.size();
            grid.max_uc = q->uc;
            grid.time_s = t;
        }
        grid.times_s.push_back(t);
        grid.samples.push_back(*q);
        grid.cells += q->cells;
    }
    for (std::size_t i = 0; i < times.size(); ++i) {
        const auto value = grid.samples[i].minimum_squared;
        if ((i && grid.samples[i - 1].minimum_squared < value) ||
            (i + 1 < times.size() && grid.samples[i + 1].minimum_squared < value))
            continue;
        double lo = times[i ? i - 1 : i], hi = times[i + 1 < times.size() ? i + 1 : i];
        if (hi - lo <= options.time_tolerance_s) continue;
        constexpr double fraction = .3819660112501051518;
        double a = std::lerp(lo, hi, fraction), b = std::lerp(lo, hi, 1. - fraction);
        auto x = probe(a);
        if (!x) return std::unexpected(x.error());
        auto y = probe(b);
        if (!y) return std::unexpected(y.error());
        while (hi - lo > options.time_tolerance_s) {
            if (!(lo < a && a < b && b < hi)) return std::unexpected(Error::no_convergence);
            if (x->minimum_squared <= y->minimum_squared) {
                hi = b;
                b = a;
                y = x;
                a = std::lerp(lo, hi, fraction);
                x = probe(a);
                if (!x) return std::unexpected(x.error());
            } else {
                lo = a;
                a = b;
                x = y;
                b = std::lerp(lo, hi, 1. - fraction);
                y = probe(b);
                if (!y) return std::unexpected(y.error());
            }
        }
    }
    result.boundary = result.time_s == times.front() || result.time_s == times.back();
    return result;
}
} // namespace conjkit::credibility
