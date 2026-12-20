/**
 * @file screen.cpp
 * @brief Outward-rounded screening bounds and constant-velocity contact intervals.
 * @author Watson
 */
#include <conjkit/screen.hpp>

#include <algorithm>
#include <cfenv>
#include <cmath>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "conjkit screening requires strict IEEE floating point"
#endif

namespace conjkit::screen {
namespace {

static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
/// @brief Positive direction for rounding away from a computed upper endpoint.
constexpr double infinity = std::numeric_limits<double>::infinity();
/// @brief Unit coordinate scaling for the Euclidean metric.
constexpr Vec3 ones{1., 1., 1.};

/**
 * @brief Check rounding and subnormal behavior without changing the FP mode.
 * @return True under round-to-nearest with gradual underflow.
 */
bool supported() noexcept {
    // Detect both flushed results and denormal inputs treated as zero.
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    return std::fegetround() == FE_TONEAREST && tiny + tiny > tiny;
}

/**
 * @brief Check all Cartesian components.
 * @param x State or dimensions in SI units.
 * @return True if every component is finite.
 */
bool finite(const Vec3& x) noexcept {
    return std::isfinite(x[0]) && std::isfinite(x[1]) && std::isfinite(x[2]);
}

/**
 * @brief Validate volume dimensions and expand a sphere to equal semi-axes.
 * @param v Requested centered shape.
 * @return Three positive lengths in meters or an invalid-volume fault.
 */
std::expected<Vec3, Error> dimensions(const Volume& v) noexcept {
    Vec3 axes{};
    if (const auto sphere = std::get_if<Sphere>(&v)) axes.fill(sphere->radius_m);
    if (const auto box = std::get_if<Box>(&v)) axes = box->half_widths_m;
    if (const auto ellipsoid = std::get_if<Ellipsoid>(&v)) axes = ellipsoid->semi_axes_m;
    if (!finite(axes) || std::min({axes[0], axes[1], axes[2]}) <= 0.)
        return std::unexpected(Error::invalid_volume);
    return axes;
}

/// @brief Closed binary64 enclosure in the units of the represented expression.
struct Bounds {
    double low{};  ///< Inclusive lower endpoint.
    double high{}; ///< Inclusive upper endpoint.

    /// @brief Check whether both endpoints define a finite interval.
    /// @return True for finite, ordered bounds, including a singleton.
    [[nodiscard]] bool valid() const noexcept {
        return std::isfinite(low) && std::isfinite(high) && low <= high;
    }
};

/**
 * @brief Wrap an exact input.
 * @param x Exact binary64 value.
 * @return Singleton interval at x.
 */
Bounds point(double x) noexcept {
    return {x, x};
}

/**
 * @brief Enclose a correctly rounded elementary operation between adjacent numbers.
 * @param x Binary64 operation result.
 * @return Outward bounds in the units of x.
 */
Bounds rounded(double x) noexcept {
    return {std::nextafter(x, -infinity), std::nextafter(x, infinity)};
}

/**
 * @brief Enclose a scalar sum, preserving exact cancellation.
 * @param a First addend.
 * @param b Second addend in the same units.
 * @return Bounds on a + b.
 */
Bounds sum(double a, double b) noexcept {
    if (a == 0. || b == 0. || a == -b) return point(a + b);
    return rounded(a + b);
}

/**
 * @brief Add two closed intervals.
 * @param a First addend.
 * @param b Second addend in the same units.
 * @return Enclosure of all sums.
 */
Bounds add(Bounds a, Bounds b) noexcept {
    return {sum(a.low, b.low).low, sum(a.high, b.high).high};
}

/**
 * @brief Negate an interval exactly.
 * @param x Input bounds.
 * @return Bounds with signs reversed and endpoints exchanged.
 */
Bounds negate(Bounds x) noexcept {
    return {-x.high, -x.low};
}

/**
 * @brief Enclose a product of nonnegative scalars.
 * @param a First factor.
 * @param b Second factor.
 * @return Nonnegative bounds on a times b.
 */
Bounds product(double a, double b) noexcept {
    if (a == 0. || b == 0.) return {};
    if (a == 1. || b == 1.) return point(a * b);
    const auto r = rounded(a * b);
    return {std::max(0., r.low), r.high};
}

/**
 * @brief Use monotonicity to multiply nonnegative intervals.
 * @param a First factor.
 * @param b Second factor.
 * @return Bounds on the product.
 */
Bounds multiply(Bounds a, Bounds b) noexcept {
    return {product(a.low, b.low).low, product(a.high, b.high).high};
}

/**
 * @brief Enclose a scalar ratio.
 * @param n Signed numerator.
 * @param d Strictly positive denominator.
 * @return Bounds on the quotient.
 */
Bounds quotient(double n, double d) noexcept {
    if (n == 0. || d == 1. || std::abs(n) == d) return point(n / d);
    return rounded(n / d);
}

/**
 * @brief Enclose a quotient of intervals.
 * @param n Signed numerator bounds.
 * @param d Strictly positive denominator bounds.
 * @return Bounds on every possible ratio.
 */
Bounds divide(Bounds n, Bounds d) noexcept {
    return {quotient(n.low, n.low < 0. ? d.low : d.high).low,
            quotient(n.high, n.high < 0. ? d.high : d.low).high};
}

/**
 * @brief Bound the absolute value of a normalized component.
 * @param x Position in meters or velocity in meters per second.
 * @param axis Positive axis length in meters.
 * @return Nonnegative dimensionless position or inverse-second velocity bounds.
 */
Bounds normalized_abs(Bounds x, double axis) noexcept {
    const double min_abs = std::max({0., x.low, -x.high});
    const double max_abs = std::max(std::abs(x.low), std::abs(x.high));
    return {std::max(0., quotient(min_abs, axis).low), quotient(max_abs, axis).high};
}

/// @brief Vertex representation of a positive quadratic metric with dimensionless value.
struct Quadratic {
    Bounds center;    ///< Unconstrained minimizing time in seconds.
    Bounds curvature; ///< Quadratic coefficient in inverse seconds squared.
};

/**
 * @brief Locate the unconstrained minimum of the squared normalized range.
 * @param state Initial relative state in fixed axes, using meters and seconds.
 * @param axes Positive coordinate scales in meters.
 * @return Time and curvature bounds or an arithmetic fault.
 */
std::expected<Quadratic, Error> minimum(const CartesianState& state, const Vec3& axes) noexcept {
    Bounds projection{}, speed2{};
    for (std::size_t i = 0; i < 3; ++i) {
        const double r = state.position_m[i], v = state.velocity_mps[i];
        if (v == 0.) continue;
        const auto p = normalized_abs(point(r), axes[i]);
        const auto u = normalized_abs(point(v), axes[i]);
        const auto term = multiply(p, u);
        projection = add(projection, (r < 0.) == (v < 0.) ? term : negate(term));
        speed2 = add(speed2, multiply(u, u));
    }
    if (!projection.valid() || !speed2.valid() || speed2.low <= 0.)
        return std::unexpected(Error::arithmetic_range);
    const auto center = divide(negate(projection), speed2);
    if (!center.valid()) return std::unexpected(Error::arithmetic_range);
    return Quadratic{center, speed2};
}

/**
 * @brief Project a time interval onto the closed observation period.
 * @param time Candidate offsets in seconds.
 * @param end End offset in seconds.
 * @return Bounds on the constrained time in seconds.
 */
Bounds clipped(Bounds time, double end) noexcept {
    return {std::clamp(time.low, 0., end), std::clamp(time.high, 0., end)};
}

/**
 * @brief Enclose one position component after linear motion.
 * @param r Initial component in meters.
 * @param v Constant velocity component in meters per second.
 * @param t Time offset in seconds.
 * @return Component bounds in meters with a single fused rounding step.
 */
Bounds coordinate(double r, double v, double t) noexcept {
    if (v == 0. || t == 0.) return point(r);
    if (t == 1.) return sum(r, v);
    return rounded(std::fma(v, t, r));
}

/**
 * @brief Evaluate squared normalized range directly to avoid discriminant cancellation.
 * @param state Initial relative state in fixed axes, using meters and seconds.
 * @param axes Positive coordinate scales in meters.
 * @param time Time offsets in seconds.
 * @return Bounds on squared dimensionless distance, using component monotonicity.
 */
Bounds metric(const CartesianState& state, const Vec3& axes, Bounds time) noexcept {
    Bounds squared{};
    for (std::size_t i = 0; i < 3; ++i) {
        const double r = state.position_m[i], v = state.velocity_mps[i];
        const double low = coordinate(r, v, v < 0. ? time.high : time.low).low;
        const double high = coordinate(r, v, v < 0. ? time.low : time.high).high;
        const auto scaled = normalized_abs({low, high}, axes[i]);
        squared = add(squared, multiply(scaled, scaled));
    }
    return squared;
}

/**
 * @brief Find the Euclidean closest approach on a closed time interval.
 * @param state Initial relative state in fixed axes, using meters and seconds.
 * @param end End offset in seconds.
 * @return Nominal miss and TCA with enclosing times, or an arithmetic fault.
 */
std::expected<LinearPass, Error> closest(const CartesianState& state, double end) noexcept {
    LinearPass pass{};
    const auto& v = state.velocity_mps;
    const auto& r = state.position_m;
    pass.plateau = v == Vec3{};
    pass.closest_window = {0., end};
    if (!pass.plateau) {
        const auto q = minimum(state, ones);
        if (!q) return std::unexpected(q.error());
        const auto t = clipped(q->center, end);
        pass.closest_window = {t.low, t.high};
        double projection = 0., speed2 = 0.;
        for (std::size_t i = 0; i < 3; ++i) {
            projection = std::fma(r[i], v[i], projection);
            speed2 = std::fma(v[i], v[i], speed2);
        }
        if (!std::isfinite(projection) || !std::isfinite(speed2) || speed2 <= 0.)
            return std::unexpected(Error::arithmetic_range);
        pass.tca_s = std::clamp(-projection / speed2, t.low, t.high);
    }
    pass.miss_m = std::hypot(std::fma(v[0], pass.tca_s, r[0]), std::fma(v[1], pass.tca_s, r[1]),
                             std::fma(v[2], pass.tca_s, r[2]));
    if (!std::isfinite(pass.miss_m)) return std::unexpected(Error::arithmetic_range);
    return pass;
}

/**
 * @brief Intersect the times spent between each pair of parallel faces.
 * @param pass Closest approach for this trajectory.
 * @param state Initial relative state in fixed axes, using meters and seconds.
 * @param axes Box half-widths in meters.
 * @param end End offset in seconds.
 * @return Contact classification and possible time range, or an arithmetic fault.
 */
std::expected<LinearPass, Error> in_box(LinearPass pass, const CartesianState& state,
                                        const Vec3& axes, double end) noexcept {
    Bounds entry = point(0.), exit = point(end);
    pass.contact = Contact::outside;
    for (std::size_t i = 0; i < 3; ++i) {
        const double r = state.position_m[i], v = state.velocity_mps[i];
        if (v == 0.) {
            if (std::abs(r) > axes[i]) return pass;
            continue;
        }
        const double offset = v < 0. ? r : -r;
        const auto speed = point(std::abs(v));
        const auto start = divide(sum(offset, -axes[i]), speed);
        const auto stop = divide(sum(offset, axes[i]), speed);
        if (!start.valid() || !stop.valid()) return std::unexpected(Error::arithmetic_range);
        entry = {std::max(entry.low, start.low), std::max(entry.high, start.high)};
        exit = {std::min(exit.low, stop.low), std::min(exit.high, stop.high)};
        if (entry.low > exit.high) return pass;
    }
    pass.contact = entry.high <= exit.low ? Contact::intersects : Contact::unresolved;
    pass.window = Window{entry.low, exit.high};
    return pass;
}

/**
 * @brief Bound the vertex and crossings of the squared normalized range.
 * @param pass Closest approach for this trajectory.
 * @param state Initial relative state in fixed axes, using meters and seconds.
 * @param axes Ellipsoid semi-axes in meters.
 * @param end End offset in seconds.
 * @return Any-time contact classification with enclosing times, or an arithmetic fault.
 */
std::expected<LinearPass, Error> in_ellipsoid(LinearPass pass, const CartesianState& state,
                                              const Vec3& axes, double end) noexcept {
    Quadratic q{};
    if (!pass.plateau) {
        const auto result = minimum(state, axes);
        if (!result) return std::unexpected(result.error());
        q = *result;
    }
    const Bounds best = metric(state, axes, clipped(q.center, end));
    if (!best.valid()) return std::unexpected(Error::arithmetic_range);
    if (best.low > 1.) {
        pass.contact = Contact::outside;
        return pass;
    }
    pass.contact = best.high <= 1. ? Contact::intersects : Contact::unresolved;
    if (pass.plateau) {
        pass.window = Window{0., end};
        return pass;
    }

    // q(t) = q(center) + curvature*(t-center)^2. Use the unconstrained
    // center for the two crossings, then trim to the actual time range.
    const Bounds bottom = metric(state, axes, q.center);
    if (!bottom.valid()) return std::unexpected(Error::arithmetic_range);
    const double depth = std::max(0., sum(1., -bottom.low).high);
    const double half2 = quotient(depth, q.curvature.low).high;
    const double half = std::nextafter(std::sqrt(half2), infinity);
    if (!std::isfinite(half)) return std::unexpected(Error::arithmetic_range);
    const double entry = std::max(0., sum(q.center.low, -half).low);
    const double exit = std::min(end, sum(q.center.high, half).high);
    if (entry > exit) {
        pass.contact = Contact::outside;
        return pass;
    }
    pass.window = Window{entry, exit};
    return pass;
}

} // namespace

std::expected<Certificate, Error> exclude(const RelativeSegment& segment,
                                          const Volume& volume) noexcept {
    if (!supported()) return std::unexpected(Error::unsupported_environment);
    const double h = segment.duration_upper_s;
    const double e = segment.endpoint_error_upper_m;
    const double a = segment.acceleration_upper_mps2;
    if (!finite(segment.start_m) || !finite(segment.end_m) || !std::isfinite(h) || h <= 0. ||
        !std::isfinite(e) || e < 0. || !std::isfinite(a) || a < 0.)
        return std::unexpected(Error::invalid_motion);
    const auto axes = dimensions(volume);
    if (!axes) return std::unexpected(axes.error());

    // Bound the departure from the endpoint chord by e + a h^2 / 8.
    const auto ah2 = product(product(a, h).high, h);
    const double pad = sum(e, product(ah2.high, .125).high).high;
    if (!std::isfinite(pad)) return std::unexpected(Error::arithmetic_range);
    const bool box = std::holds_alternative<Box>(volume);
    double lower = 0., upper = 0.;
    for (std::size_t i = 0; i < 3; ++i) {
        const double x = segment.start_m[i], y = segment.end_m[i];
        const double nearest = std::max({0., std::min(x, y), -std::max(x, y)});
        const double gap = std::max(0., sum(nearest, -pad).low);
        const auto gap2 = product(gap, gap);
        const auto accumulated = sum(lower, gap2.low);
        if (!gap2.valid() || !accumulated.valid()) return std::unexpected(Error::arithmetic_range);
        lower = accumulated.low;
        const double square = product((*axes)[i], (*axes)[i]).high;
        upper = box ? sum(upper, square).high : std::max(upper, square);
    }
    if (!std::isfinite(lower) || !std::isfinite(upper))
        return std::unexpected(Error::arithmetic_range);
    return Certificate{lower > upper, pad, lower, upper};
}

std::expected<LinearPass, Error> linear(const CartesianState& relative, double duration_s,
                                        const Volume& volume) noexcept {
    if (!supported()) return std::unexpected(Error::unsupported_environment);
    if (!finite(relative.position_m) || !finite(relative.velocity_mps) ||
        !std::isfinite(duration_s) || duration_s <= 0.)
        return std::unexpected(Error::invalid_motion);
    const auto axes = dimensions(volume);
    if (!axes) return std::unexpected(axes.error());
    const auto pass = closest(relative, duration_s);
    if (!pass) return pass;
    if (std::holds_alternative<Box>(volume)) return in_box(*pass, relative, *axes, duration_s);
    return in_ellipsoid(*pass, relative, *axes, duration_s);
}
} // namespace conjkit::screen
