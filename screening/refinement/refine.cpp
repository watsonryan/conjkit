/**
 * @file refine.cpp
 * @brief Bounded de Casteljau subdivision of position and its derivative.
 * @author Watson
 */
#include <conjkit/refine.hpp>

#include <algorithm>
#include <cfenv>
#include <cmath>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "Cubic contact bounds require strict floating point"
#endif

namespace conjkit::screen {
namespace {
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
/// @brief Positive direction for rounding upper endpoints outward.
constexpr double up = std::numeric_limits<double>::infinity();

/// @brief Closed bounds on one real quantity.
struct Interval {
    double lo; ///< Lower endpoint.
    double hi; ///< Upper endpoint.
};

/// @brief Control polygons for a single dyadic subinterval.
struct Node {
    std::array<std::array<Interval, 4>, 3> position; ///< Cubic coordinates in meters.
    std::array<std::array<Interval, 3>, 3> rate;     ///< One third of d(position)/du in meters.
    double start;                                    ///< Exact normalized start.
    double end;                                      ///< Exact normalized end.
    unsigned depth;                                  ///< Subdivisions from the original polynomial.
};

/**
 * @brief Test prerequisites for outward rounding operations.
 * @return True under round-to-nearest with gradual underflow.
 */
bool strict_mode() noexcept {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    return std::fegetround() == FE_TONEAREST && tiny + tiny > tiny;
}

/**
 * @brief Extract positive axis scales for the selected predicate.
 * @param volume Centered shape with lengths in meters.
 * @return Three axis lengths in meters, or a volume fault.
 */
std::expected<Vec3, RefineError> scales(const Volume& volume) noexcept {
    Vec3 axes{};
    if (const auto* s = std::get_if<Sphere>(&volume)) axes.fill(s->radius_m);
    if (const auto* e = std::get_if<Ellipsoid>(&volume)) axes = e->semi_axes_m;
    if (const auto* b = std::get_if<Box>(&volume)) axes = b->half_widths_m;
    for (double length : axes)
        if (!(length > 0.) || !std::isfinite(length))
            return std::unexpected(RefineError::invalid_volume);
    return axes;
}

/**
 * @brief Add two interval endpoints with outward rounding.
 * @param a First bound.
 * @param b Second bound in the same units.
 * @param direction Negative infinity for a lower bound, positive infinity for an upper bound.
 * @return A one-sided bound on the sum, preserving known exact operations.
 */
double directed_sum(double a, double b, double direction) noexcept {
    if (a == 0. || b == 0. || a == -b) return a + b;
    return std::nextafter(a + b, direction);
}

/**
 * @brief Initialize control polygons, differentiating only once before subdivision.
 * @param segment Cubic control points in meters and total duration in seconds.
 * @param node Receives the normalized unit interval and its bounded coefficients.
 * @return Success or a fault on nonfinite data or arithmetic overflow.
 */
std::expected<void, RefineError> initialize(const CubicSegment& segment, Node& node) noexcept {
    if (!std::isfinite(segment.duration_s) || segment.duration_s <= 0.)
        return std::unexpected(RefineError::invalid_motion);
    node.start = 0.;
    node.end = 1.;
    node.depth = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            const double value = segment.control_m[j][i];
            if (!std::isfinite(value)) return std::unexpected(RefineError::invalid_motion);
            node.position[i][j] = {value, value};
            if (j == 0) continue;
            const double previous = segment.control_m[j - 1][i];
            const double lo = directed_sum(value, -previous, -up);
            const double hi = directed_sum(value, -previous, up);
            if (!std::isfinite(lo) || !std::isfinite(hi))
                return std::unexpected(RefineError::arithmetic_range);
            node.rate[i][j - 1] = {lo, hi};
        }
    }
    return {};
}

/**
 * @brief Bound a midpoint, including subnormal rounding of each half.
 * @param a First endpoint bound.
 * @param b Second endpoint bound in matching units.
 * @param direction Outward rounding direction for this endpoint.
 * @return Bound tightened by the convex hull of the two inputs.
 */
double average(double a, double b, double direction) noexcept {
    if (a == b) return a;
    const double first = std::nextafter(.5 * a, direction);
    const double last = std::nextafter(.5 * b, direction);
    return std::clamp(directed_sum(first, last, direction), std::min(a, b), std::max(a, b));
}

/**
 * @brief Split a univariate Bernstein polynomial at its exact midpoint.
 * @tparam N Number of coefficients, four for position and three for its derivative.
 * @param polygon Original coefficients in meters, copied for the recurrence.
 * @param left Output coefficients on the first half.
 * @param right Output coefficients on the second half.
 */
template <std::size_t N>
void bisect(std::array<Interval, N> polygon, std::array<Interval, N>& left,
            std::array<Interval, N>& right) noexcept {
    for (std::size_t count = N; count > 0; --count) {
        left[N - count] = polygon[0];
        right[count - 1] = polygon[count - 1];
        for (std::size_t i = 1; i < count; ++i) {
            const auto a = polygon[i - 1], b = polygon[i];
            polygon[i - 1] = {average(a.lo, b.lo, -up), average(a.hi, b.hi, up)};
        }
    }
}

/**
 * @brief Subdivide both Cartesian control polygons consistently.
 * @param parent Source dyadic interval.
 * @param left Output for the earlier half.
 * @param right Output for the later half.
 */
void split(const Node& parent, Node& left, Node& right) noexcept {
    left.start = parent.start;
    right.end = parent.end;
    left.end = right.start = .5 * (parent.start + parent.end);
    left.depth = right.depth = parent.depth + 1;
    for (std::size_t i = 0; i < 3; ++i) {
        bisect(parent.position[i], left.position[i], right.position[i]);
        bisect(parent.rate[i], left.rate[i], right.rate[i]);
    }
}

/**
 * @brief Bound a polynomial by the convex hull of its Bernstein coefficients.
 * @tparam N Number of bounded coefficients.
 * @param coefficients Control values in the same units.
 * @return Range enclosing the entire closed subinterval.
 */
template <std::size_t N> Interval hull(const std::array<Interval, N>& coefficients) noexcept {
    auto range = coefficients.front();
    for (const auto& x : coefficients) {
        range.lo = std::min(x.lo, range.lo);
        range.hi = std::max(x.hi, range.hi);
    }
    return range;
}

/**
 * @brief Bound a squared coordinate normalized by a semi-axis.
 * @param x Nonnegative absolute coordinate bound in meters at most the semi-axis.
 * @param axis Positive semi-axis in meters.
 * @param direction Outward rounding direction.
 * @return One-sided bound on the dimensionless squared ratio.
 */
double metric_term(double x, double axis, double direction) noexcept {
    if (x == 0.) return 0.;
    if (x == axis) return 1.;
    const double ratio = std::max(0., std::nextafter(x / axis, direction));
    return std::max(0., std::nextafter(ratio * ratio, direction));
}

/**
 * @brief Bound volume membership on the entire closed subinterval.
 * @param position Coordinate enclosures in meters.
 * @param axes Positive half-widths or semi-axes in meters.
 * @param box Select rectangular slabs instead of a normalized quadratic.
 * @return A proof of uniform membership, uniform disjointness, or uncertainty.
 */
Occupancy membership(const std::array<Interval, 3>& position, const Vec3& axes, bool box) noexcept {
    double lower = 0., upper = 0.;
    bool enclosed = true;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto [lo, hi] = position[i];
        const double nearest = std::max({0., lo, -hi});
        const double farthest = std::max(std::abs(lo), std::abs(hi));
        if (nearest > axes[i]) return Occupancy::outside;
        if (farthest > axes[i]) enclosed = false;
        if (box) continue;
        lower = directed_sum(lower, metric_term(nearest, axes[i], -up), -up);
        if (lower > 1.) return Occupancy::outside;
        if (enclosed) {
            upper = directed_sum(upper, metric_term(farthest, axes[i], up), up);
            if (upper > 1.) enclosed = false;
        }
    }
    return enclosed ? Occupancy::inside : Occupancy::unresolved;
}

/**
 * @brief Bound one sixth of the derivative of squared distance with respect to normalized time.
 * @param node Subinterval containing the derivative coefficients in meters.
 * @param position Coordinate bounds in meters.
 * @return Guaranteed sign or possible stationarity, or an arithmetic fault.
 */
std::expected<RangeTrend, RefineError> trend(const Node& node,
                                             const std::array<Interval, 3>& position) noexcept {
    bool constant = true;
    Interval slope{0., 0.};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto x = position[i], v = hull(node.rate[i]);
        if (v.lo == 0. && v.hi == 0.) continue;
        constant = false;
        const auto [lo, hi] = std::minmax({x.lo * v.lo, x.lo * v.hi, x.hi * v.lo, x.hi * v.hi});
        slope.lo = directed_sum(slope.lo, std::nextafter(lo, -up), -up);
        slope.hi = directed_sum(slope.hi, std::nextafter(hi, up), up);
        if (!std::isfinite(slope.lo) || !std::isfinite(slope.hi))
            return std::unexpected(RefineError::arithmetic_range);
    }
    if (constant) return RangeTrend::plateau;
    if (slope.lo > 0.) return RangeTrend::increasing;
    if (slope.hi < 0.) return RangeTrend::decreasing;
    return RangeTrend::possible_stationary;
}

/**
 * @brief Enclose physical time using outward-rounded fractions of the duration.
 * @param node Exact fractional subinterval.
 * @param duration Original segment duration in seconds.
 * @return Closed outer time bounds in seconds, clipped to the full domain.
 */
Window seconds(const Node& node, double duration) noexcept {
    return {std::max(0., std::nextafter(node.start * duration, -up)),
            std::min(duration, std::nextafter(node.end * duration, up))};
}
} // namespace

std::expected<Refinement, RefineError> refine(const CubicSegment& segment, const Volume& volume,
                                              RefinementOptions options,
                                              std::span<Cell> output) noexcept {
    if (!strict_mode()) return std::unexpected(RefineError::unsupported_environment);
    if (!(options.tolerance_s > 0.) || !std::isfinite(options.tolerance_s) ||
        options.max_depth > max_refinement_depth || options.max_nodes == 0)
        return std::unexpected(RefineError::invalid_options);
    if (output.empty()) return std::unexpected(RefineError::no_storage);
    const auto axes = scales(volume);
    if (!axes) return std::unexpected(axes.error());
    const bool box = std::holds_alternative<Box>(volume);
    std::array<Node, max_refinement_depth + 1> stack;
    const auto root = initialize(segment, stack[0]);
    if (!root) return std::unexpected(root.error());
    std::size_t pending = 1;
    Refinement result{};
    while (pending > 0) {
        const Node node = stack[--pending];
        ++result.nodes;
        const std::array<Interval, 3> coordinates{hull(node.position[0]), hull(node.position[1]),
                                                  hull(node.position[2])};
        const auto direction = trend(node, coordinates);
        if (!direction) return std::unexpected(direction.error());
        const auto where = membership(coordinates, *axes, box);
        StopReason stop = StopReason::certified;
        if (where == Occupancy::unresolved || *direction == RangeTrend::possible_stationary) {
            // Compare dyadic widths exactly. Scale the tolerance up instead of
            // trusting a potentially rounded subnormal duration.
            const double width = (node.end - node.start) * segment.duration_s;
            const bool narrow = width < std::numeric_limits<double>::min()
                                    ? std::ldexp(options.tolerance_s,
                                                 static_cast<int>(node.depth)) >= segment.duration_s
                                    : width <= options.tolerance_s;
            // Reserve a node evaluation and output slot for each pending sibling.
            if (narrow)
                stop = StopReason::tolerance;
            else if (node.depth == options.max_depth) {
                ++result.depth_limited;
                stop = StopReason::depth_limit;
            } else if (options.max_nodes - result.nodes < pending + 2) {
                ++result.node_limited;
                stop = StopReason::node_limit;
            } else if (output.size() - result.used < pending + 2) {
                ++result.capacity_limited;
                stop = StopReason::capacity_limit;
            } else {
                split(node, stack[pending + 1], stack[pending]);
                pending += 2;
                continue;
            }
            ++result.unresolved;
        }
        output[result.used++] = {node.start, node.end,   seconds(node, segment.duration_s),
                                 where,      *direction, stop};
    }
    return result;
}
} // namespace conjkit::screen
