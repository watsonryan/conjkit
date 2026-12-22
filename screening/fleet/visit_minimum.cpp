/**
 * @file visit_minimum.cpp
 * @brief Isolate a unique closest approach using one-sided trends and interval curvature.
 * @author Watson
 */
#include <conjkit/orbital_fleet.hpp>
#include "core/numerics/interval_bounds.hpp"
#include <algorithm>
#include <cmath>

namespace conjkit::orbital_fleet {
namespace {
/// @brief Arithmetic enclosures for the nominal interpolant. The schedule separately
/// incorporates physical errors when bracketing every possible closest approach.
using Interval = interval::Range;

/// @brief Prove strict convexity of nominal squared range on a single slab.
/// @param a Restricted primary cubic.
/// @param b Restricted secondary cubic.
/// @param domain Relevant original normalized fraction.
/// @return True when the interval lower bound on r'·r' + r·r'' is positive.
bool convex(const trajectory::Arc& a, const trajectory::Arc& b, Interval domain) {
    Interval curvature;
    const Interval error = Interval{a.control_roundoff_m} + b.control_roundoff_m;
    if (!error.finite()) return false;
    for (unsigned k = 0; k < 3; ++k) {
        std::array<Interval, 4> x;
        std::array<Interval, 3> v;
        std::array<Interval, 2> acceleration;
        for (unsigned i = 0; i < 4; ++i) {
            x[i] = Interval{b.control_m[i][k]} - a.control_m[i][k] + Interval{-error.hi, error.hi};
            if (i) v[i - 1] = 3. * (x[i] - x[i - 1]);
            if (i >= 2) acceleration[i - 2] = 2. * (v[i - 1] - v[i - 2]);
        }
        // Bernstein bases are nonnegative and sum to one at every parameter.
        auto hull = [&](auto controls) {
            // Enclose only the stationary band. A second extremum outside
            // this visit may prevent a certificate on the full source slab.
            if (domain.lo > 0. || domain.hi < 1.) {
                for (auto n = controls.size() - 1; n > 0; --n)
                    for (std::size_t j = 0; j < n; ++j)
                        controls[j] = controls[j] + domain * (controls[j + 1] - controls[j]);
                return controls.front();
            }
            Interval result = controls.front();
            for (auto c : controls) {
                if (!c.finite()) return Interval{1., -1.};
                result.lo = std::min(result.lo, c.lo);
                result.hi = std::max(result.hi, c.hi);
            }
            return result;
        };
        const auto velocity = hull(v);
        auto square = velocity * velocity;
        if (!square.finite()) return false;
        square.lo = std::max(0., square.lo);
        curvature = curvature + square + hull(x) * hull(acceleration);
    }
    return curvature.finite() && curvature.lo > 0.;
}
/// @brief Exclude a local maximum where two strictly convex slabs meet.
/// @param a Primary track.
/// @param b Secondary track.
/// @param i Index of the slab right of the join.
/// @param t Common TAI boundary.
/// @return True for a smooth join or compatible one-sided range derivatives.
bool compatible(const trajectory::Track& a, const trajectory::Track& b, std::size_t i, Instant t) {
    const auto smooth = [&](const trajectory::Track& track) {
        const auto& left = track.arcs[i - 1];
        const auto& right = track.arcs[i];
        return left.state.begin == right.state.begin ||
               (left.profile == trajectory::Profile::cubic &&
                right.profile == trajectory::Profile::cubic);
    };
    if (smooth(a) && smooth(b)) return true; // Common stencil or shared Hermite velocity.
    // A LINEAR profile follows the chord even when a measured velocity differs.
    // At least one derivative directed out of the knot must be nonnegative.
    for (bool forward : {false, true}) {
        const auto& x = a.arcs[forward ? i : i - 1];
        const auto& y = b.arcs[forward ? i : i - 1];
        const unsigned end = forward ? 0 : 1;
        if ((forward ? x.state.begin : x.state.end) != t ||
            (forward ? y.state.begin : y.state.end) != t)
            continue;
        Interval slope;
        for (unsigned k = 0; k < 3; ++k) {
            const auto speed = [&](const trajectory::Arc& arc) -> Interval {
                const auto& s = arc.state;
                if (arc.profile == trajectory::Profile::cubic)
                    return s.samples[end].velocity_mps[k];
                const auto ns = std::uint64_t(s.end.tai_ns) - std::uint64_t(s.begin.tai_ns);
                const double scale = 1.e9 / static_cast<double>(ns);
                return (Interval{s.samples[1].position_m[k]} - s.samples[0].position_m[k]) *
                       interval::widen(scale, scale);
            };
            auto delta =
                Interval{y.state.samples[end].position_m[k]} - x.state.samples[end].position_m[k];
            slope = slope + delta * (speed(y) - speed(x));
        }
        if (slope.finite() && (forward ? slope.lo >= 0. : slope.hi <= 0.)) return true;
    }
    return false;
}

/// @brief Establish an exact common nominal position across a declared discontinuity.
/// @param track Verified independent source support.
/// @param i First slab following the break.
/// @param epoch Shared physical instant.
/// @return Identical original positions or exact, roundoff-free controls when the other object
///         does not have a source knot at this epoch.
std::optional<Vec3> exact_position(const trajectory::Track& track, std::size_t i, Instant epoch) {
    const auto& left = track.arcs[i - 1];
    const auto& right = track.arcs[i];
    for (const auto& transition : track.transitions)
        if (transition.epoch == epoch &&
            (transition.kind == trajectory::BoundaryKind::estimate_reset ||
             transition.kind == trajectory::BoundaryKind::gap))
            return {};
    if (left.state.end == epoch && right.state.begin == epoch) {
        const auto& a = left.state.samples.back().position_m;
        if (a == right.state.samples.front().position_m) return a;
        return {};
    }
    if (left.control_roundoff_m == 0. && right.control_roundoff_m == 0. &&
        left.control_m.back() == right.control_m.front())
        return left.control_m.back();
    return {};
}
} // namespace

std::expected<TcaWindow, MinimumIssue> diagnose_minimum(const Pair& pair,
                                                        const trajectory::Ledger& ledger,
                                                        std::optional<std::size_t> visit) {
    using enum MinimumIssue;
    const auto& study = pair.detail;
    const auto tracks = ledger.tracks();
    const auto a_track = std::ranges::find(tracks, pair.primary, &trajectory::Track::id);
    const auto b_track = std::ranges::find(tracks, pair.secondary, &trajectory::Track::id);
    if (a_track == tracks.end() || b_track == tracks.end() || a_track == b_track ||
        a_track->provenance != pair.primary_source ||
        b_track->provenance != pair.secondary_source ||
        study.boundaries.size() != ledger.edges().size() ||
        !std::ranges::equal(study.boundaries, ledger.edges(), {}, &schedule::Boundary::time))
        return std::unexpected(stale);
    if (study.unavailable && !visit) return std::unexpected(missing_coverage);
    if (study.limited) return std::unexpected(work_limit);
    if (study.visits.empty()) return std::unexpected(no_visit);
    if (!visit && study.visits.size() != 1) return std::unexpected(multiple_visits);
    if (visit.value_or(0) >= study.visits.size()) return std::unexpected(stale);
    const auto& v = study.visits[visit.value_or(0)];
    if (!v.confirmed) return std::unexpected(unconfirmed);
    if (v.first_cell >= v.end_cell || v.end_cell > study.cells.size())
        return std::unexpected(stale);
    const std::size_t lo = visit ? v.first_cell : 0, hi = visit ? v.end_cell : study.cells.size();
    const auto& cells = study.cells;
    // A gap elsewhere does not affect a local minimum isolated on both sides
    // by proved separation. Never treat the edge of missing support as an exit.
    if (study.unavailable) {
        if (!lo || hi == cells.size() || cells[lo - 1].occupancy != screen::Occupancy::outside ||
            cells[hi].occupancy != screen::Occupancy::outside)
            return std::unexpected(missing_coverage);
        for (auto k = lo; k <= hi; ++k) {
            const auto& left = cells[k - 1];
            const auto& right = cells[k];
            if (left.slab == right.slab) {
                if (left.end_fraction != right.begin_fraction) return std::unexpected(stale);
            } else if (right.slab != left.slab + 1 || left.end_fraction != 1. ||
                       right.begin_fraction != 0.) {
                return std::unexpected(missing_coverage);
            }
        }
    }
    using Trend = screen::RangeTrend;
    std::optional<std::size_t> impulse;
    for (auto k = lo; k < hi; ++k) {
        const auto& cell = cells[k];
        if (cell.slab >= ledger.edges().size() - 1) return std::unexpected(stale);
        if (cell.trend == Trend::plateau) return std::unexpected(plateau);
        if (cell.begin_fraction == 0. && study.boundaries[cell.slab].impulse) {
            if (cell.slab == 0 || k == lo || impulse) return std::unexpected(unsupported_boundary);
            impulse = cell.slab;
        }
        if (cell.end_fraction == 1. && k + 1 == hi && study.boundaries[cell.slab + 1].impulse)
            return std::unexpected(unsupported_boundary);
    }
    std::size_t first = lo;
    while (first < hi && cells[first].trend == Trend::decreasing)
        ++first;
    std::size_t last = first;
    while (last < hi && cells[last].trend == Trend::possible_stationary)
        ++last;
    for (auto i = last; i < hi; ++i)
        if (cells[i].trend != Trend::increasing) return std::unexpected(competing_extrema);
    if (first < v.first_cell || last > v.end_cell) return std::unexpected(competing_extrema);

    // A strict one-sided minimum at a domain endpoint, or a cusp with no ambiguous cells.
    if (first == last) {
        if (first == lo || first == hi) {
            if (impulse || (first == lo ? lo != 0 : hi != cells.size()))
                return std::unexpected(unsupported_boundary);
            const auto t = first == lo ? ledger.edges().front() : ledger.edges().back();
            return TcaWindow::between(t, t).value();
        }
        const auto& left = cells[first - 1];
        const auto& right = cells[first];
        if (left.slab + 1 != right.slab || left.end_fraction != 1. || right.begin_fraction != 0. ||
            (impulse && *impulse != right.slab))
            return std::unexpected(unsupported_boundary);
        const auto t = ledger.edges()[right.slab];
        if (!exact_position(*a_track, right.slab, t) || !exact_position(*b_track, right.slab, t))
            return std::unexpected(unsupported_boundary);
        return TcaWindow::between(t, t).value();
    }
    if (first == lo || last == hi) return std::unexpected(competing_extrema);
    // A connected band of possible stationary cells can hide several minima.
    // Prove that the nominal squared range changes direction exactly once.
    if (impulse && (*impulse <= cells[first].slab || *impulse > cells[last - 1].slab))
        return std::unexpected(unsupported_boundary);
    for (auto i = cells[first].slab; i <= cells[last - 1].slab; ++i) {
        if (!convex(a_track->arcs[i], b_track->arcs[i], {0., 1.})) {
            const Interval band{i == cells[first].slab ? cells[first].begin_fraction : 0.,
                                i == cells[last - 1].slab ? cells[last - 1].end_fraction : 1.};
            if (!convex(a_track->arcs[i], b_track->arcs[i], band))
                return std::unexpected(unproved_curvature);
        }
        if (i != cells[first].slab && i != impulse &&
            !compatible(*a_track, *b_track, i, study.boundaries[i].time))
            return std::unexpected(unsupported_boundary);
    }
    if (impulse) {
        // A zero separation at a shared exact limit is an attained global lower bound.
        // Strict convexity on either side plus the exterior signs excludes any second minimum.
        const auto t = ledger.edges()[*impulse];
        const auto a = exact_position(*a_track, *impulse, t),
                   b = exact_position(*b_track, *impulse, t);
        if (!a || !b || *a != *b) return std::unexpected(unsupported_boundary);
        return TcaWindow::between(t, t).value();
    }
    auto endpoint = [&](const schedule::Cell& c, bool upper) -> std::optional<Instant> {
        const auto a = study.boundaries[c.slab].time, b = study.boundaries[c.slab + 1].time;
        const auto width = std::uint64_t(b.tai_ns) - std::uint64_t(a.tai_ns);
        if (width > (std::uint64_t{1} << 52)) return {};
        const double n = static_cast<double>(width);
        const double dx = upper ? std::ceil(std::nextafter(n * c.end_fraction, n))
                                : std::floor(std::nextafter(n * c.begin_fraction, 0.));
        return Instant{a.tai_ns + static_cast<std::int64_t>(dx)};
    };
    const auto a = endpoint(cells[first], false), b = endpoint(cells[last - 1], true);
    if (!a || !b) return std::unexpected(time_range);
    return TcaWindow::between(*a, *b).value();
}
std::optional<TcaWindow> minimum(const Pair& pair, const trajectory::Ledger& ledger,
                                 std::optional<std::size_t> visit) {
    const auto result = diagnose_minimum(pair, ledger, visit);
    if (!result) return {};
    return *result;
}
} // namespace conjkit::orbital_fleet
