/**
 * @file fleet_minima.hpp
 * @brief Find each local minimum of nominal pair separation inside a spherical search bound.
 * @author Watson
 */
#pragma once

#include "closest.hpp"
#include "pair_probability.hpp"
#include "../core/relative_roundoff.hpp"
#include <numeric>

namespace conjkit::pair_screen::detail {

/// @brief One estimated local minimum, independent of how many visits the screen contains.
struct FleetMinimum {
    Instant tca{};      ///< Time rounded to the nearest nanosecond for output only.
    double miss_m{};    ///< Center-to-center separation in meters.
    double speed_mps{}; ///< Relative speed in m/s, using the right-hand limit at a cusp.
    Vec3 position{};    ///< Secondary minus primary position in meters.
    Vec3 velocity{};    ///< Secondary minus primary velocity in m/s.
    std::array<CartesianState, 2> states{}; ///< Both inertial Cartesian states in SI units.
    std::array<std::optional<CartesianCovariance>, 2> covariances{}; ///< Inertial SI matrices.
    std::array<std::string_view, 2> covariance_reason{}; ///< Cause of each absent matrix.
    std::array<std::optional<Vec3>, 2> rtn_m{}; ///< Other object in each body's own RTN frame.
    std::optional<double> pc{};   ///< Local disk probability, including a computed zero.
    std::string_view pc_reason{}; ///< Cause of an absent local estimate.
    std::optional<pc::CovarianceAudit>
        covariance_audit{}; ///< Projected variance decision for the local method.
};

/// @brief Nominal geometry and any unclassified intervals on one common time grid.
struct FleetResult {
    std::vector<FleetMinimum> events; ///< Local minima within the requested radius, in time order.
    std::vector<Gap> gaps;            ///< Explicit barriers to complete event enumeration.
    std::size_t pruned{};             ///< Slabs rejected using disjoint position bounds.
};

/// @brief Exclude a pair only when one axis separates the two entire position hulls.
/// @details Each hull may cover a larger time interval than the common slab. The two sets of
/// control points need no temporal alignment. Bounds account for construction roundoff only.
/// @param a Primary supported arc.
/// @param b Secondary supported arc.
/// @param radius_m Maximum center distance in meters.
/// @return True if all nominal distances exceed the requested radius.
inline bool fleet_separated(const trajectory::Arc& a, const trajectory::Arc& b, double radius_m) {
    using relative_roundoff::plus;
    const double limit = plus(plus(radius_m, a.control_roundoff_m), b.control_roundoff_m);
    for (unsigned k = 0; k < 3; ++k) {
        const auto axis = [k](const Vec3& x) { return x[k]; };
        const auto [lo, hi] = std::ranges::minmax_element(a.control_m, {}, axis);
        const auto [left, right] = std::ranges::minmax_element(b.control_m, {}, axis);
        if ((*lo)[k] - (*right)[k] > limit || (*left)[k] - (*hi)[k] > limit) return true;
    }
    return false;
}

namespace minima {
using closest_detail::Curve;
/// @brief Arcs from one normalized track on consecutive slabs.
using Arcs = std::span<const trajectory::Arc>;

/// @brief Signs immediately inside the endpoints and the Bernstein variation count.
struct Signs {
    int first{};        ///< First nonzero sign, zero if the slope vanishes throughout.
    int last{};         ///< Last nonzero sign, zero for a plateau.
    unsigned changes{}; ///< Upper bound on roots in the open interval.
    bool valid{true};   ///< False on loss of arithmetic range.
};

/// @brief Count changes in nonzero coefficients to isolate strict extrema.
/// @param slope Bernstein coefficients of ten times position dotted with velocity.
/// @return One-sided signs and number of variations.
inline Signs signs(const Row<6>& slope) {
    Signs result;
    for (const auto v : slope) {
        if (!std::isfinite(v.hi) || (v.hi != 0. && !std::isnormal(v.hi))) result.valid = false;
        if (v.hi == 0.) continue;
        const int sign = v.hi < 0. ? -1 : 1;
        if (!result.first) result.first = sign;
        if (result.last && result.last != sign) ++result.changes;
        result.last = sign;
    }
    return result;
}

/// @brief Refine a negative-to-positive crossing known to be alone in an open interval.
/// @param slope Quintic coefficients on that interval.
/// @param start Offset from the current slab's left epoch in nanoseconds.
/// @param width Interval duration in nanoseconds.
/// @return Estimated root offset, retaining precision below integer nanoseconds.
inline Wide crossing(Row<6> slope, Wide start, double width) {
    // One variation implies one simple root. Do not round the endpoints to absolute epochs.
    // 2^53 ns is the longest admitted original support.
    while (width > 1.e-10) {
        Row<6> left{}, right{};
        for (unsigned n = 6; n > 0; --n) {
            left[6 - n] = slope[0];
            right[n - 1] = slope[n - 1];
            for (unsigned k = 1; k < n; ++k)
                slope[k - 1] = slope[k - 1] * .5 + slope[k] * .5;
        }
        width *= .5;
        if (slope[0].hi == 0.) return start + width;
        if (slope[0].hi < 0.) {
            start = start + width;
            slope = right;
        } else
            slope = left;
    }
    return start + width * .5;
}

/// @brief Check if a multiple root on the integer epoch grid accounts for every variation.
/// @details De Casteljau evaluation at the reduced rational offset avoids rounding the fraction.
/// If all m final ordinates vanish at level m, the polynomial and its first m-1 derivatives
/// vanish there. An unresolved cluster must otherwise remain an explicit gap.
/// @param slope Original quintic over the entire slab.
/// @param duration Slab length in integer nanoseconds.
/// @param offset Candidate interior offset in integer nanoseconds.
/// @param count Number of variations remaining on the subinterval.
/// @return True for a root of at least the required multiplicity.
inline bool repeated(Row<6> slope, std::uint64_t duration, std::uint64_t offset, unsigned count) {
    const auto divisor = std::gcd(duration, offset);
    const double a = static_cast<double>((duration - offset) / divisor);
    const double b = static_cast<double>(offset / divisor);
    for (unsigned n = 6; n > count; --n)
        for (unsigned k = 1; k < n; ++k)
            slope[k - 1] = slope[k - 1] * a + slope[k] * b;
    return std::all_of(slope.begin(), slope.begin() + count, [](Wide x) { return x.hi == 0.; });
}

/// @brief Subdivide multi-root spans until all minima are isolated, including split-point roots.
/// @param curve Relative cubic and its quadratic velocity controls.
/// @param slope Coefficients of the range derivative scaled by range.
/// @param direction One-sided signs and derivative variation count.
/// @param start Left offset from the slab's first epoch in ns.
/// @param width Current interval duration in ns.
/// @param[in,out] budget Remaining subdivisions on this original slab.
/// @param multiple Check the original polynomial for a multiple root on the integer time grid.
/// @param emit Evaluate one minimum using the original two trajectories.
/// @return Empty on complete isolation or a reason to retain an unresolved interval.
template <class Multiple, class Emit>
std::string_view isolate(const Curve& curve, const Row<6>& slope, Signs direction, Wide start,
                         double width, unsigned& budget, const Multiple& multiple,
                         const Emit& emit) {
    if (!direction.valid) return "arithmetic_range";
    if (!direction.first) return "plateau";
    if (!direction.changes) return {};
    if (direction.changes == 1) {
        if (direction.first < 0) return emit(crossing(slope, start, width));
        return {};
    }
    if (!budget) return "work_limit";
    if (width <= 1. && width > .5) {
        const double knot = std::round((start + width * .5).hi);
        const double local = (knot - start).hi;
        if (local > 0. && local < width && multiple(knot, direction.changes))
            return (direction.first < 0 && direction.last > 0) ? emit(knot) : std::string_view{};
    }
    if (width < 1.e-9) return "unresolved_extrema";
    --budget;
    Curve left, right;
    closest_detail::split(curve.x, left.x, right.x);
    closest_detail::split(curve.v, left.v, right.v);
    const auto l = closest_detail::range_slope(left), r = closest_detail::range_slope(right);
    const auto before = signs(l), after = signs(r);
    const double half = width * .5;
    const auto middle = start + half;
    auto issue = isolate(left, l, before, start, half, budget, multiple, emit);
    if (l.back().hi == 0. && before.last < 0 && after.first > 0) {
        if (const auto why = emit(middle); !why.empty()) issue = why;
    }
    const auto next = isolate(right, r, after, middle, half, budget, multiple, emit);
    return issue.empty() ? next : issue;
}

/// @brief Recover the exact nominal endpoint data of a common slab on the original stencils.
/// @param a Primary arc containing the slab.
/// @param b Secondary arc containing the slab.
/// @param lo First instant of the common slab.
/// @param hi Last instant of the common slab.
/// @return Relative controls for 3x and dt·v, preserving the signs of the range derivative.
inline Curve restrict_pair(const trajectory::Arc& a, const trajectory::Arc& b, Instant lo,
                           Instant hi) {
    Curve curve;
    for (unsigned end = 0; end < 2; ++end) {
        const auto t = end ? hi : lo;
        const auto p = sample(a, t, 0.), q = sample(b, t, 0.);
        for (unsigned k = 0; k < 3; ++k) {
            curve.x[end * 3][k] = q.position[k] - p.position[k];
            curve.v[end * 2][k] = q.velocity[k] - p.velocity[k];
        }
    }
    // Positive common factors do not change the roots. Avoid dividing a Hermite tangent
    // by three, which can split a repeated zero into multiple nearby extrema.
    const auto dt = Wide{static_cast<double>(elapsed(lo, hi))} / 1.e9;
    for (unsigned k = 0; k < 3; ++k) {
        curve.x[0][k] = 3. * curve.x[0][k];
        curve.x[3][k] = 3. * curve.x[3][k];
        curve.v[0][k] = dt * curve.v[0][k];
        curve.v[2][k] = dt * curve.v[2][k];
        curve.x[1][k] = curve.x[0][k] + curve.v[0][k];
        curve.x[2][k] = curve.x[3][k] - curve.v[2][k];
        curve.v[1][k] = curve.x[2][k] - curve.x[1][k];
    }
    return curve;
}

/// @brief Estimate local probability only for a supported smooth encounter model.
/// @param request Validated sphere, selected integral and physical assumptions.
/// @param bodies Relative state and two marginal covariances in their common inertial basis.
/// @param[in,out] event Physical geometry and destination for the optional estimate.
/// @return Empty on success or an explicit reason for an absent estimate.
inline std::string_view local_pc(const Request& request,
                                 const std::array<encounter::Object, 2>& bodies,
                                 FleetMinimum& event) {
    if (!request.method) return "not_requested";
    if (!request.primary || !request.secondary) return "missing_radius";
    if (!request.independent) return "missing_dependence";
    if (!event.pc_reason.empty()) return event.pc_reason;
    for (auto why : event.covariance_reason)
        if (!why.empty()) return why;
    const auto projection = encounter::prepare(
        bodies[0], bodies[1], encounter::Independent{},
        {request.minimum_speed_mps, request.refinement.tolerance_s, accepts_semidefinite(request)});
    if (!projection)
        return encounter::error_name(projection.error())
            .substr(std::string_view{"encounter."}.size());
    Visit visit;
    const auto why = integrate(projection->plane,
                               request.primary->meters + request.secondary->meters, request, visit);
    if (visit.pc) event.pc = visit.pc->value;
    event.covariance_audit = visit.covariance;
    return why;
}

/// @brief Resolve a candidate on both original stencils before any epoch rounding affects geometry.
/// @param tracks Pair of arc sequences over the supplied common slabs.
/// @param i Slab index, using the right-hand limit at a shared knot.
/// @param origin First epoch of this slab.
/// @param ns Candidate nanosecond offset inside this slab.
/// @param request Screening threshold, radius and method controls.
/// @param[out] result Destination for the encounter when it meets the threshold.
/// @return Empty on success or a numerical failure of the nominal geometry.
inline std::string_view record(const std::array<Arcs, 2>& tracks, std::size_t i, Instant origin,
                               Wide ns, const Request& request, FleetResult& result) {
    const auto rounded = std::llround(ns.hi) - (ns.hi - std::floor(ns.hi) == .5 && ns.lo < 0.);
    FleetMinimum event;
    event.tca = {origin.tai_ns + rounded};
    const double residual = (ns - static_cast<double>(rounded)).hi;
    const std::array states{sample(tracks[0][i], event.tca, residual),
                            sample(tracks[1][i], event.tca, residual)};
    for (unsigned k = 0; k < 3; ++k) {
        event.position[k] = (states[1].position[k] - states[0].position[k]).hi;
        event.velocity[k] = (states[1].velocity[k] - states[0].velocity[k]).hi;
    }
    const auto length = [](Vec3 x) { return std::hypot(x[0], x[1], x[2]); };
    event.miss_m = length(event.position);
    event.speed_mps = length(event.velocity);
    if (!std::isfinite(event.miss_m) || !std::isfinite(event.speed_mps)) return "arithmetic_range";
    if (event.miss_m > request.sphere.radius_m) return {};
    std::array<encounter::Object, 2> bodies{};
    // Translation and common velocity cancel on projection with inertial covariances.
    bodies[1].state = {event.position, event.velocity};
    for (unsigned n = 0; n < 2; ++n) {
        const auto& arc = tracks[n][i];
        auto& body = bodies[n];
        body.frame =
            arc.frame == ReferenceFrame::gcrf ? encounter::Frame::gcrf : encounter::Frame::eme2000;
        body.epoch = event.tca;
        body.basis = encounter::Basis::inertial;
        auto delta = event.position;
        for (unsigned k = 0; k < 3; ++k) {
            event.states[n].position_m[k] = states[n].position[k].hi;
            event.states[n].velocity_mps[k] = states[n].velocity[k].hi;
            if (n) delta[k] = -delta[k];
        }
        event.rtn_m[n] = rtn(states[n], delta);
        if (arc.profile != trajectory::Profile::cubic ||
            (ns.hi == 0. && i && tracks[n][i - 1].profile != trajectory::Profile::cubic))
            event.pc_reason = "linear_interpolation";
        auto j = i;
        // A peer's interior time edge can subdivide the first arc following a burn.
        // Only the original segment start is the maneuver epoch.
        const bool at_transition = arc.impulse_at_start && origin == arc.state.begin && ns.hi == 0.;
        if (at_transition) event.pc_reason = "trajectory_transition";
        if (ns.hi == 0. && i && !at_transition &&
            arc.covariance_status != trajectory::Status::available &&
            tracks[n][i - 1].status == trajectory::Status::available &&
            tracks[n][i - 1].covariance_status == trajectory::Status::available)
            --j;
        auto& matrix = event.covariances[n].emplace();
        event.covariance_reason[n] =
            covariance(n + 1, tracks[n][j], residual, body, &matrix, accepts_semidefinite(request));
        if (!event.covariance_reason[n].empty()) event.covariances[n].reset();
    }
    event.pc_reason = local_pc(request, bodies, event);
    result.events.push_back(std::move(event));
    return {};
}
} // namespace minima

/// @brief Find every strict nominal minimum inside a search sphere on consecutive common slabs.
/// @details A clipped endpoint counts only if stationary and locally minimal on its available side.
/// A flat range inside the sphere or exhausted isolation budget leaves an explicit gap.
/// @param edges Increasing time edges of the common slabs.
/// @param a Primary arcs covering the corresponding slabs, possibly wider than those slabs.
/// @param b Secondary arcs in the same inertial axes and order.
/// @param request Validated positive screening radius and optional single-method controls.
/// @param owned Optional slab to report. Neighboring slabs then supply one-sided limits only.
/// @return Ordered estimates and diagnostics, independent of visit coalescing.
inline FleetResult fleet_minima(std::span<const Instant> edges, minima::Arcs a, minima::Arcs b,
                                const Request& request, std::optional<std::size_t> owned = {}) {
    FleetResult result;
    if ((owned && *owned >= a.size()) || edges.size() < 2 || edges.size() != a.size() + 1 ||
        a.size() != b.size() || !(request.sphere.radius_m > 0.) ||
        !std::isfinite(request.sphere.radius_m) ||
        (request.method && static_cast<unsigned>(*request.method) >= keys.size()) ||
        !request.methods.empty()) {
        result.gaps.push_back({edges.empty() ? Instant{} : edges.front(),
                               edges.empty() ? Instant{} : edges.back(), "invalid_input"});
        return result;
    }
    int previous{};
    const std::array tracks{a, b};
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (owned && i > *owned) break;
        const bool report = !owned || i == *owned;
        const auto lo = edges[i], hi = edges[i + 1];
        const auto issue = [&](std::string_view why) {
            if (report && !why.empty()) result.gaps.push_back({lo, hi, why});
        };
        const auto left = previous;
        previous = 0;
        if (a[i].status != trajectory::Status::available ||
            b[i].status != trajectory::Status::available) {
            issue(status_reason(a[i].status != trajectory::Status::available ? a[i].status
                                                                             : b[i].status));
            continue;
        }
        if (lo >= hi || a[i].frame != b[i].frame || lo < a[i].state.begin ||
            lo < b[i].state.begin || hi > a[i].state.end || hi > b[i].state.end) {
            issue("invalid_input");
            continue;
        }
        if (fleet_separated(a[i], b[i], request.sphere.radius_m)) {
            ++result.pruned;
            continue;
        }
        const auto curve = minima::restrict_pair(a[i], b[i], lo, hi);
        const auto slope = closest_detail::range_slope(curve);
        const auto direction = minima::signs(slope);
        if (!direction.valid) {
            issue("arithmetic_range");
            continue;
        }
        if (!direction.first) {
            const auto& p = curve.x.front();
            if (std::hypot(p[0].hi, p[1].hi, p[2].hi) / 3. <= request.sphere.radius_m)
                issue("plateau");
            continue;
        }
        previous = direction.last;
        if (!report) continue;
        const auto emit = [&](Wide ns) {
            return minima::record(tracks, i, lo, ns, request, result);
        };
        if (direction.first > 0 && (left < 0 || (i == 0 && slope.front().hi == 0.)))
            issue(emit(0.));
        unsigned budget = request.refinement.max_nodes;
        const double width = static_cast<double>(elapsed(lo, hi));
        const auto multiple = [&](double knot, unsigned count) {
            return minima::repeated(slope, elapsed(lo, hi), static_cast<std::uint64_t>(knot),
                                    count);
        };
        issue(minima::isolate(curve, slope, direction, 0., width, budget, multiple, emit));
        if (i + 1 == a.size() && direction.last < 0 && slope.back().hi == 0.) issue(emit(width));
    }
    return result;
}

/// @brief Enumerate local minima of one normalized pair on its original common time grid.
/// @param ledger Two tracks in the same inertial frame.
/// @param request Sphere radius and optional single probability method.
/// @return Nominal minima and any unclassified time intervals.
inline FleetResult fleet_minima(const trajectory::Ledger& ledger, const Request& request) {
    const auto tracks = ledger.tracks();
    if (tracks.size() != 2) return fleet_minima(ledger.edges(), {}, {}, request);
    return fleet_minima(ledger.edges(), tracks[0].arcs, tracks[1].arcs, request);
}
} // namespace conjkit::pair_screen::detail
