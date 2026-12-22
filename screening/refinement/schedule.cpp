/**
 * @file schedule.cpp
 * @brief Enclose rotating screens, uncertain cubic trajectories and shared-edge visits.
 * @author Watson
 */
#include <conjkit/schedule.hpp>
#include "core/numerics/relative_roundoff.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "Scheduled coverage requires strict floating-point evaluation"
#endif

namespace conjkit::schedule {
namespace {
using screen::Occupancy;
using screen::RangeTrend;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
/// @brief Direction of outward upper rounding.
constexpr double inf = std::numeric_limits<double>::infinity();

/// @brief Check round-to-nearest and gradual underflow.
/// @return True when supported interval prerequisites are active.
bool strict() {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    return std::fegetround() == FE_TONEAREST && tiny + tiny > tiny;
}

/// @brief Check a nonnegative deterministic bound.
/// @param x Supplied scalar in its declared units.
/// @return True for finite, nonnegative values.
bool bound(double x) {
    return std::isfinite(x) && x >= 0.;
}

/// @brief Closed real interval with finite endpoints.
/// @details Only an Arithmetic combines intervals, and it records any operation that has no
/// finite enclosure.
struct I {
    double lo; ///< Inclusive lower bound.
    double hi; ///< Inclusive upper bound.
};

/// @brief Form a singleton interval.
/// @param x Finite exact binary64 value.
/// @return Degenerate interval at the requested value.
I point(double x) {
    return {x, x};
}

/// @brief Bound the magnitude of an interval.
/// @param x Signed range.
/// @return Nonnegative range of absolute values.
I magnitude(I x) {
    return {std::max({0., x.lo, -x.hi}), std::max(-x.lo, x.hi)};
}

/// @brief Three Cartesian coordinate intervals.
using Box = std::array<I, 3>;

/// @brief Read centered shape lengths in axis order.
/// @param volume Radius, semi-axes or half-widths in meters.
/// @return Three equivalent lengths.
Vec3 axes(const screen::Volume& volume) {
    if (const auto* s = std::get_if<screen::Sphere>(&volume))
        return {s->radius_m, s->radius_m, s->radius_m};
    if (const auto* b = std::get_if<screen::Box>(&volume)) return b->half_widths_m;
    return std::get<screen::Ellipsoid>(volume).semi_axes_m;
}

/// @brief Check positive lengths and a uniformly nonvanishing interpolated quaternion.
/// @param sweep Requested shape and frame path.
/// @return True for supported paths and finite error bounds.
bool valid(const Sweep& sweep) {
    if (sweep.first.index() != sweep.last.index() || !bound(sweep.dimension_error_m) ||
        !bound(sweep.rotation_error_rad))
        return false;
    for (auto v : {axes(sweep.first), axes(sweep.last)})
        for (double x : v)
            if (!(x > sweep.dimension_error_m) || !std::isfinite(x)) return false;
    // For both endpoints at least one component is substantial. A common
    // non-reversing component proves nonvanishing on the open interval.
    bool start = false, end = false, nonzero = false;
    for (std::size_t i = 0; i < 4; ++i) {
        const auto a = sweep.begin_frame[i], b = sweep.end_frame[i];
        if (!(std::abs(a) <= 1. && std::abs(b) <= 1.)) return false;
        start |= std::abs(a) >= .25;
        end |= std::abs(b) >= .25;
        nonzero |=
            (a != 0. || b != 0.) && (a == 0. || b == 0. || std::signbit(a) == std::signbit(b));
    }
    return start && end && nonzero;
}

/// @brief Check cubic coefficients and all supplied uncertainty bounds.
/// @param motion Trajectory over one slab.
/// @return True for finite controls and nonnegative finite errors.
bool valid(const Motion& motion) {
    for (const auto& p : motion.control_m)
        for (double x : p)
            if (!std::isfinite(x)) return false;
    return bound(motion.error.position_m) &&
           (!motion.error.derivative_m || bound(*motion.error.derivative_m));
}

/// @brief Enclose a Bernstein polynomial by its coefficient hull.
/// @tparam N Number of coefficients.
/// @param polygon Control points of the restricted trajectory.
/// @return Component-wise bounds.
template <std::size_t N> Box hull(const std::array<Box, N>& polygon) {
    auto result = polygon[0];
    for (const auto& p : polygon)
        for (std::size_t k = 0; k < 3; ++k) {
            result[k].lo = std::min(result[k].lo, p[k].lo);
            result[k].hi = std::max(result[k].hi, p[k].hi);
        }
    return result;
}

/// @brief One node on the dyadic subdivision stack.
struct Node {
    std::array<Box, 4> x; ///< Nominal position controls in meters.
    std::array<Box, 3> v; ///< Derivative controls in meters per original time fraction.
    I time;               ///< Exact normalized interval.
    unsigned depth;       ///< Bisections from root.
};

/// @brief Outward-rounded interval arithmetic of one analysis, with a record of any loss.
/// @details An operation that has no finite enclosure sets lost and returns an infinite
/// bound in place of the finite one. Values computed after a loss prove nothing. The
/// function that owns the object tests lost after each step, before it stores or returns
/// anything derived from that step, so no such value leaves this file. A loss never clears.
struct Arithmetic {
    bool lost{}; ///< Set once an operation had no finite enclosure.

    /// @brief Round one computed value outward and guard overflow.
    /// @param x Result of one correctly rounded operation.
    /// @param direction Either positive or negative infinity.
    /// @return Finite one-sided bound. When none exists, the loss is recorded and the infinity
    /// in that direction is returned, which is still a bound.
    double out(double x, double direction) noexcept {
        const auto y = std::nextafter(x, direction);
        if (!std::isfinite(x) || !std::isfinite(y)) [[unlikely]] {
            lost = true;
            return direction;
        }
        return y;
    }

    /// @brief Bound one endpoint of a sum while preserving exact cancellation.
    /// @param a First summand.
    /// @param b Second summand.
    /// @param d Outward direction for this endpoint.
    /// @return One-sided rounded bound.
    double add(double a, double b, double d) noexcept {
        return a == 0. || b == 0. || a == -b ? a + b : out(a + b, d);
    }

    /// @brief Bound an interval sum.
    /// @param a First summand.
    /// @param b Second summand.
    /// @return Outward sum enclosure.
    I sum(I a, I b) noexcept { return {add(a.lo, b.lo, -inf), add(a.hi, b.hi, inf)}; }

    /// @brief Bound an interval difference.
    /// @param a Minuend.
    /// @param b Subtrahend.
    /// @return Outward difference enclosure.
    I difference(I a, I b) noexcept { return sum(a, I{-b.hi, -b.lo}); }

    /// @brief Bound a product with exact zero and identity handling.
    /// @param a First factor.
    /// @param b Second factor.
    /// @return Outward product enclosure.
    I product(I a, I b) noexcept {
        if (a.lo == a.hi) {
            if (a.lo == 0.) return point(0.);
            if (a.lo == 1.) return b;
            if (a.lo == -1.) return {-b.hi, -b.lo};
        }
        if (b.lo == b.hi && (b.lo == 0. || std::abs(b.lo) == 1.)) return product(b, a);
        const auto [lo, hi] = std::minmax({a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi});
        return {out(lo, -inf), out(hi, inf)};
    }

    /// @brief Bound a square with a nonnegative lower limit.
    /// @param x Signed range.
    /// @return Squared interval.
    I square(I x) noexcept {
        auto a = magnitude(x);
        const auto squared = product(a, a);
        return {std::max(0., squared.lo), squared.hi};
    }

    /// @brief Bound division by a strictly positive denominator.
    /// @param a Signed numerator.
    /// @param b Positive range.
    /// @return Quotient enclosure. A denominator that is not strictly positive is recorded as a
    /// loss and gives the whole real line.
    I divide(I a, I b) noexcept {
        if (!(b.lo > 0.)) {
            lost = true;
            return {-inf, inf};
        }
        if (a.lo == 0. && a.hi == 0.) return point(0.);
        const auto lo = a.lo / (a.lo < 0. ? b.lo : b.hi);
        const auto hi = a.hi / (a.hi > 0. ? b.lo : b.hi);
        return {out(lo, -inf), out(hi, inf)};
    }

    /// @brief Enclose an affine function at a dyadic fraction.
    /// @param a Initial value or enclosure.
    /// @param b Final value or enclosure.
    /// @param u Exact dyadic interpolation fraction.
    /// @return Outward interpolation clamped to the convex hull.
    I mix(I a, I b, double u) noexcept {
        if (u == 0. || (a.lo == b.lo && a.hi == b.hi)) return a;
        if (u == 1.) return b;
        auto c = sum(product(point(1. - u), a), product(point(u), b));
        return {std::max(c.lo, std::min(a.lo, b.lo)), std::min(c.hi, std::max(a.hi, b.hi))};
    }

    /// @brief Enclose a scalar affine function over an entire time cell.
    /// @param a Initial scalar.
    /// @param b Final scalar.
    /// @param u Closed dyadic time domain.
    /// @return Interval spanning both endpoint enclosures.
    I affine(double a, double b, I u) noexcept {
        auto first = mix(point(a), point(b), u.lo), last = mix(point(a), point(b), u.hi);
        return {std::min(first.lo, last.lo), std::max(first.hi, last.hi)};
    }

    /// @brief Enclose a cross product in right-handed axes.
    /// @param a First vector.
    /// @param b Second vector.
    /// @return Component enclosures.
    Box cross(const Box& a, const Box& b) noexcept {
        return {difference(product(a[1], b[2]), product(a[2], b[1])),
                difference(product(a[2], b[0]), product(a[0], b[2])),
                difference(product(a[0], b[1]), product(a[1], b[0]))};
    }

    /// @brief Bound the normalized linear quaternion action without taking a square root.
    /// @param x Nominal position enclosure in meters.
    /// @param sweep Orientation path from inertial to shape axes.
    /// @param u Exact dyadic cell.
    /// @param norm Upper bound on position norm in meters.
    /// @return Enclosures of the rotated nominal components in meters.
    Box rotate(const Box& x, const Sweep& sweep, I u, double norm) noexcept {
        const auto& a = sweep.begin_frame;
        const auto& b = sweep.end_frame;
        if (a == Quaternion{1, 0, 0, 0} && a == b) return x;
        const I w = affine(a[0], b[0], u);
        Box v{};
        I denominator = square(w);
        for (std::size_t k = 0; k < 3; ++k) {
            v[k] = affine(a[k + 1], b[k + 1], u);
            denominator = sum(denominator, square(v[k]));
        }
        Box result{};
        if (denominator.lo <= 0.) {
            // Component intervals can all contain zero even for a nonsingular path.
            result.fill(I{-norm, norm});
            return result;
        }
        auto inner = cross(v, x);
        for (std::size_t k = 0; k < 3; ++k)
            inner[k] = sum(inner[k], product(w, x[k]));
        const auto outer = cross(v, inner);
        for (std::size_t k = 0; k < 3; ++k)
            result[k] = sum(x[k], divide(product(point(2.), outer[k]), denominator));
        return result;
    }

    /// @brief Bound a nonnegative squared ratio while preserving exact equality.
    /// @param x Nonnegative component magnitude in meters.
    /// @param a Axis length in meters, at least x.
    /// @param direction Rounding direction.
    /// @return Lower or upper bound on the dimensionless contribution.
    double term(double x, double a, double direction) noexcept {
        if (x == 0.) return 0.;
        if (x == a) return 1.;
        const auto r = std::max(0., out(x / a, direction));
        return std::max(0., out(r * r, direction));
    }

    /// @brief Classify an entire closed cell using interval shape dimensions and position.
    /// @param position Nominal component enclosures in inertial axes, meters.
    /// @param error Position error bound in meters.
    /// @param sweep Interpolated axes, dimensions and residual error bounds.
    /// @param u Exact normalized time interval.
    /// @return Uniform disjointness, uniform contact or unresolved membership.
    Occupancy membership(const Box& position, double error, const Sweep& sweep, I u) noexcept {
        const auto first = axes(sweep.first), last = axes(sweep.last);
        auto projected = position;
        if (!std::holds_alternative<screen::Sphere>(sweep.first)) {
            double norm = 0.;
            for (const auto& x : position)
                norm = add(norm, magnitude(x).hi, inf);
            projected = rotate(position, sweep, u, norm);
            const auto displacement =
                product(point(norm), point(std::min(2., sweep.rotation_error_rad)));
            error = add(error, displacement.hi, inf);
        }
        const bool box = std::holds_alternative<screen::Box>(sweep.first);
        bool inside = true;
        double low = 0., high = 0.;
        for (std::size_t k = 0; k < 3; ++k) {
            const auto a = sum(affine(first[k], last[k], u),
                               I{-sweep.dimension_error_m, sweep.dimension_error_m});
            const auto x = magnitude(sum(projected[k], I{-error, error}));
            if (x.lo > a.hi) return Occupancy::outside;
            if (x.hi > a.lo) inside = false;
            if (box) continue;
            low = add(low, term(x.lo, a.hi, -inf), -inf);
            if (low > 1.) return Occupancy::outside;
            if (inside) {
                high = add(high, term(x.hi, a.lo, inf), inf);
                if (high > 1.) inside = false;
            }
        }
        return inside ? Occupancy::inside : Occupancy::unresolved;
    }

    /// @brief Subdivide all three Cartesian components at a normalized midpoint.
    /// @tparam N Number of Bernstein coefficients.
    /// @param polygon Full parent coefficients.
    /// @param[out] left First half coefficients.
    /// @param[out] right Second half coefficients.
    template <std::size_t N>
    void bisect(std::array<Box, N> polygon, std::array<Box, N>& left,
                std::array<Box, N>& right) noexcept {
        for (std::size_t n = N; n > 0; --n) {
            left[N - n] = polygon[0];
            right[n - 1] = polygon[n - 1];
            for (std::size_t i = 1; i < n; ++i)
                for (std::size_t k = 0; k < 3; ++k)
                    polygon[i - 1][k] = mix(polygon[i - 1][k], polygon[i][k], .5);
        }
    }

    /// @brief Establish the sign of the derivative of squared Euclidean range.
    /// @param x Nominal position enclosures in meters.
    /// @param v Nominal derivative enclosures in meters per original fraction.
    /// @param error Uniform position and derivative uncertainty.
    /// @return Signed trend, exact plateau or possible stationarity.
    RangeTrend trend(const Box& x, const Box& v, const ErrorBounds& error) noexcept {
        if (!error.derivative_m && error.position_m != 0.) return RangeTrend::possible_stationary;
        const auto r = error.derivative_m.value_or(0.);
        I slope = point(0.);
        bool constant = true;
        for (std::size_t k = 0; k < 3; ++k) {
            const I rate = sum(v[k], I{-r, r});
            if (rate.lo == 0. && rate.hi == 0.) continue;
            constant = false;
            slope = sum(slope, product(sum(x[k], I{-error.position_m, error.position_m}), rate));
        }
        if (constant) return RangeTrend::plateau;
        if (slope.lo > 0.) return RangeTrend::increasing;
        if (slope.hi < 0.) return RangeTrend::decreasing;
        return RangeTrend::possible_stationary;
    }

    /// @brief Bound elapsed seconds without signed subtraction overflow.
    /// @param begin Earlier TAI timestamp.
    /// @param end Later TAI timestamp.
    /// @return Upper bound on the elapsed seconds.
    double elapsed(Instant begin, Instant end) noexcept {
        const auto ns =
            static_cast<std::uint64_t>(end.tai_ns) - static_cast<std::uint64_t>(begin.tai_ns);
        return out(out(static_cast<double>(ns), inf) / 1.e9, inf);
    }

    /// @brief Prepare both position and normalized derivative hulls even for an excluded slab.
    /// @param[out] root Full unit-interval Bernstein controls.
    /// @param motion Validated one-sided relative motion.
    void initialize(Node& root, const Motion& motion) noexcept {
        root.time = {0., 1.};
        root.depth = 0;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t k = 0; k < 3; ++k) {
                root.x[i][k] = point(motion.control_m[i][k]);
                if (i != 0)
                    root.v[i - 1][k] =
                        product(point(3.), difference(root.x[i][k], root.x[i - 1][k]));
            }
    }
};

/// @brief Preserve a provable trend without subdividing a certified exterior slab.
/// @param motion Original relative controls and errors.
/// @return Unknown trend when the derivative cannot be enclosed.
RangeTrend exterior_trend(const Motion& motion) {
    Arithmetic arithmetic;
    Node root;
    arithmetic.initialize(root, motion);
    const auto sign = arithmetic.trend(hull(root.x), hull(root.v), motion.error);
    return arithmetic.lost ? RangeTrend::possible_stationary : sign;
}

/// @brief Build a complete dyadic partition, reserving work for pending siblings.
/// @param[in,out] study Shared result with the boundaries already allocated.
/// @param slab Index of the current closed slab.
/// @param motion Validated relative trajectory.
/// @param sweep Validated volume model.
/// @param options Per-slab tolerance and work limits.
/// @return False when an enclosure was lost. The caller then discards the cells of this
/// slab. The count of nodes examined before the loss stays in the report.
bool partition(Study& study, std::size_t slab, const Motion& motion, const Sweep& sweep,
               screen::RefinementOptions options) {
    auto& report = study.slabs[slab];
    auto& first = study.boundaries[slab];
    auto& last = study.boundaries[slab + 1];
    Arithmetic arithmetic;
    const auto duration = arithmetic.elapsed(first.time, last.time);
    std::array<Node, screen::max_refinement_depth + 1> stack;
    auto& root = stack[0];
    arithmetic.initialize(root, motion);
    const auto begin =
        arithmetic.membership(root.x.front(), motion.error.position_m, sweep, point(0.));
    const auto end =
        arithmetic.membership(root.x.back(), motion.error.position_m, sweep, point(1.));
    if (arithmetic.lost) return false;
    std::size_t pending = 1;
    while (pending) {
        const auto node = stack[--pending];
        ++report.nodes;
        const auto x = hull(node.x);
        const auto contact = arithmetic.membership(x, motion.error.position_m, sweep, node.time);
        const auto sign = arithmetic.trend(x, hull(node.v), motion.error);
        if (arithmetic.lost) return false;
        Stop stop = Stop::certified;
        if (contact == Occupancy::unresolved || sign == RangeTrend::possible_stationary) {
            if (contact != Occupancy::unresolved && motion.error.position_m > 0. &&
                !motion.error.derivative_m)
                stop = Stop::missing_derivative;
            else if (std::ldexp(duration, -static_cast<int>(node.depth)) <= options.tolerance_s)
                stop = Stop::tolerance;
            else if (node.depth >= options.max_depth)
                stop = Stop::depth_limit;
            else if (options.max_nodes - report.nodes < pending + 2)
                stop = Stop::node_limit;
            else {
                auto& left = stack[pending + 1];
                auto& right = stack[pending];
                const double mid = .5 * (node.time.lo + node.time.hi);
                left.time = {node.time.lo, mid};
                right.time = {mid, node.time.hi};
                left.depth = right.depth = node.depth + 1;
                arithmetic.bisect(node.x, left.x, right.x);
                arithmetic.bisect(node.v, left.v, right.v);
                if (arithmetic.lost) return false;
                pending += 2;
                continue;
            }
        }
        study.cells.push_back({slab, node.time.lo, node.time.hi, contact, sign, stop});
    }
    first.after = begin;
    last.before = end;
    report.count = study.cells.size() - report.first_cell;
    report.status = Status::analyzed;
    return true;
}

/// @brief Bound directional support for all times and screening orientations.
/// @param sweep Validated length and rotation profiles.
/// @return Outward circumsphere radius or infinity if the computation overflows.
double support(const Sweep& sweep) {
    using namespace relative_roundoff;
    const auto a = axes(sweep.first), b = axes(sweep.last);
    double radius = 0.;
    for (unsigned j = 0; j < 3; ++j) {
        const double extent = plus(std::max(a[j], b[j]), sweep.dimension_error_m);
        if (std::holds_alternative<screen::Box>(sweep.first))
            radius = plus(radius, times(extent, extent));
        else
            radius = std::max(radius, extent);
    }
    if (std::holds_alternative<screen::Box>(sweep.first))
        return std::nextafter(std::sqrt(radius), inf);
    return radius;
}

/// @brief Prove strict separation on one signed axis of the complete relative control hull.
/// @param motion Validated controls and total physical and numerical position uncertainty.
/// @param sweep Validated time-varying shape and rotation.
/// @return A separation proof, or no proof when support overlaps or arithmetic is inconclusive.
std::optional<Exclusion> separate(const Motion& motion, const Sweep& sweep) {
    const double radius = support(sweep);
    if (!std::isfinite(radius)) return {};
    for (unsigned j = 0; j < 3; ++j) {
        for (bool negative : {false, true}) {
            double lo = inf;
            for (const auto& p : motion.control_m)
                lo = std::min(lo, negative ? -p[j] : p[j]);
            const auto enlarged = std::nextafter(lo - motion.error.position_m, -inf);
            const auto margin = std::nextafter(enlarged - radius, -inf);
            if (margin > 0. && std::isfinite(margin))
                return Exclusion{j, negative, motion.error.position_m, enlarged, radius, margin};
        }
    }
    return {};
}

/// @brief Validate and analyze one slab, isolating faults from adjacent work.
/// @param[in,out] study Aggregate records and cells.
/// @param i Slab index.
/// @param input One-sided trajectory and volume data or gaps.
/// @param options Refinement policy for this slab.
/// @param indexed Enable strict geometric separation certificates.
void analyze(Study& study, std::size_t i, const Slab& input, screen::RefinementOptions options,
             bool indexed) {
    auto& report = study.slabs[i];
    report.first_cell = study.cells.size();
    if (!input.motion)
        report.status = input.volume ? Status::missing_motion : Status::missing_both;
    else if (!input.volume)
        report.status = Status::missing_volume;
    else if (!valid(*input.motion))
        report.status = Status::invalid_motion;
    else if (!valid(*input.volume))
        report.status = Status::invalid_volume;
    else {
        if (indexed) report.exclusion = separate(*input.motion, *input.volume);
        if (report.exclusion) {
            study.boundaries[i].after = Occupancy::outside;
            study.boundaries[i + 1].before = Occupancy::outside;
            study.cells.push_back(
                {i, 0., 1., Occupancy::outside, exterior_trend(*input.motion), Stop::excluded});
            report.status = Status::analyzed;
            report.count = 1;
            return;
        }
        if (!partition(study, i, *input.motion, *input.volume, options)) {
            study.cells.resize(report.first_cell);
            report.status = Status::arithmetic_range;
        }
    }
    if (report.status != Status::analyzed) ++study.unavailable;
}

/// @brief Recognize an incident endpoint with retained contact evidence.
/// @param side One-sided classification, absent on an unavailable slab.
/// @return True for a possible or proven contact.
bool retained(std::optional<Occupancy> side) {
    return side && *side != Occupancy::outside;
}

/// @brief Join temporally adjacent candidates while preserving one-sided evidence and gaps.
/// @param[in,out] study Completed partitions and boundary evidence.
void reconcile(Study& study) {
    for (std::size_t i = 0; i < study.boundaries.size(); ++i) {
        auto& edge = study.boundaries[i];
        if (retained(edge.before))
            edge.owner = i - 1;
        else if (retained(edge.after))
            edge.owner = i;
    }
    for (std::size_t i = 0; i < study.cells.size(); ++i) {
        const auto& cell = study.cells[i];
        const auto s = cell.slab;
        const auto& left = study.boundaries[s];
        const auto& right = study.boundaries[s + 1];
        study.limited += cell.stop == Stop::node_limit || cell.stop == Stop::depth_limit;
        study.uncertain_contact += cell.occupancy == Occupancy::unresolved;
        study.uncertain_trend += cell.trend == RangeTrend::possible_stationary;
        const bool same = i && study.cells[i - 1].slab == s;
        if (cell.trend == RangeTrend::possible_stationary || cell.trend == RangeTrend::plateau) {
            if (same && !study.stationary.empty() && study.stationary.back().end_cell == i)
                study.stationary.back().end_cell = i + 1;
            else
                study.stationary.push_back({i, i + 1});
        }
        if (cell.occupancy == Occupancy::outside) continue;
        const bool shared = retained(left.before) && retained(left.after);
        const bool confirmed = cell.occupancy == Occupancy::inside ||
                               (cell.begin_fraction == 0. && left.after == Occupancy::inside) ||
                               (cell.end_fraction == 1. && right.before == Occupancy::inside);
        if (!study.visits.empty() && study.visits.back().end_cell == i && (same || shared)) {
            study.visits.back().end_cell = i + 1;
            study.visits.back().confirmed |= confirmed;
        } else
            study.visits.push_back({i, i + 1, confirmed});
    }
}
} // namespace

bool Study::retain_at_tca() const noexcept {
    if (slabs.empty() || unavailable != 0 || cells.empty() || boundaries.size() != slabs.size() + 1)
        return true;
    for (const auto& boundary : boundaries)
        if (boundary.owner) return true;
    for (const auto& cell : cells)
        if (cell.occupancy != Occupancy::outside &&
            (cell.trend == RangeTrend::possible_stationary || cell.trend == RangeTrend::plateau))
            return true;
    return false;
}

std::expected<ErrorBounds, Error>
hermite_error(double duration_upper_s, double fourth_derivative_mps4, double endpoint_position_m,
              double endpoint_velocity_mps, double control_roundoff_m) noexcept {
    if (!strict()) return std::unexpected(Error::unsupported_environment);
    if (!(duration_upper_s > 0.) || !std::isfinite(duration_upper_s) ||
        !bound(fourth_derivative_mps4) || !bound(endpoint_position_m) ||
        !bound(endpoint_velocity_mps) || !bound(control_roundoff_m))
        return std::unexpected(Error::invalid_bounds);
    Arithmetic arithmetic;
    const auto sum = [&](I a, I b) { return arithmetic.sum(a, b); };
    const auto times = [&](I a, I b) { return arithmetic.product(a, b); };
    const auto h = point(duration_upper_s);
    const auto remainder = times(times(times(times(point(fourth_derivative_mps4), h), h), h), h);
    const auto p = point(endpoint_position_m), v = times(h, point(endpoint_velocity_mps)),
               c = point(control_roundoff_m);
    const auto position =
        sum(sum(sum(arithmetic.divide(remainder, point(384.)), p), times(point(.25), v)), c);
    const auto derivative =
        sum(sum(sum(times(point(.5), remainder), times(point(3.), p)), times(point(2.), v)),
            times(point(6.), c));
    if (arithmetic.lost) return std::unexpected(Error::arithmetic_range);
    return ErrorBounds{position.hi, derivative.hi};
}

namespace {
/// @brief Validate the entire grid and reconcile the selected traversal mode.
/// @param edges Common TAI instants.
/// @param inputs Independent closed slab models.
/// @param options Limits for each surviving slab.
/// @param indexed Enable control-hull pruning.
/// @return Complete geometric study or structural failure.
std::expected<Study, Error> traverse(std::span<const Instant> edges, std::span<const Slab> inputs,
                                     screen::RefinementOptions options, bool indexed) {
    if (!strict()) return std::unexpected(Error::unsupported_environment);
    if (edges.size() < 2 || edges.size() - 1 != inputs.size())
        return std::unexpected(Error::invalid_grid);
    if (!std::isfinite(options.tolerance_s) || options.tolerance_s <= 0. || !options.max_nodes ||
        options.max_depth > screen::max_refinement_depth)
        return std::unexpected(Error::invalid_options);
    Study study{};
    study.slabs.resize(inputs.size());
    study.boundaries.reserve(edges.size());
    for (std::size_t i = 0; i < edges.size(); ++i) {
        if (i && edges[i] <= edges[i - 1]) return std::unexpected(Error::invalid_grid);
        study.boundaries.push_back(
            {edges[i], i < inputs.size() && inputs[i].impulse_at_start, {}, {}, {}});
    }
    for (std::size_t i = 0; i < inputs.size(); ++i)
        analyze(study, i, inputs[i], options, indexed);
    reconcile(study);
    return study;
}
} // namespace

std::expected<Study, Error> scan(std::span<const Instant> edges, std::span<const Slab> inputs,
                                 screen::RefinementOptions options) {
    return traverse(edges, inputs, options, false);
}

std::expected<Study, Error> scan_indexed(std::span<const Instant> edges,
                                         std::span<const Slab> inputs,
                                         screen::RefinementOptions options) {
    return traverse(edges, inputs, options, true);
}
} // namespace conjkit::schedule
