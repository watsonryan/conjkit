/**
 * @file refine.cpp
 * @brief Analytic and rational checks for bounded cubic contact and stationarity refinement.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/refine.hpp>

#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>

namespace {
using namespace conjkit;
using namespace conjkit::screen;

/// @brief Caller storage for small, fully refined test cases.
using Partition = std::array<Cell, 1024>;

/// @brief x(u) = 3(4u-1)(2u-1)(4u-3) meters with three passes through the origin.
constexpr CubicSegment repeated{
    {Vec3{-9., 0., 0.}, Vec3{13., 0., 0.}, Vec3{-13., 0., 0.}, Vec3{9., 0., 0.}}, 10.25};

/// @brief Radius in meters separating the three visits of the test trajectory.
constexpr Sphere ball{.125};

/**
 * @brief Check exact partition, outward time bounds and work counters.
 * @param cells Caller output buffer containing the partition.
 * @param summary Successful refinement statistics.
 * @param segment Source segment in meters and seconds.
 * @param options Requested time tolerance and limits.
 */
void coverage(std::span<const Cell> cells, Refinement summary, const CubicSegment& segment,
              RefinementOptions options) {
    CHECK(summary.used > 0 && summary.used <= cells.size());
    CHECK(summary.nodes == 2 * summary.used - 1 && summary.nodes <= options.max_nodes);
    double previous = 0.;
    std::size_t unresolved = 0, depth = 0, work = 0, capacity = 0;
    for (const auto& cell : cells.first(summary.used)) {
        CHECK(cell.begin_fraction == previous && cell.end_fraction > cell.begin_fraction);
        CHECK(cell.time_bounds_s.begin_s >= 0. && cell.time_bounds_s.end_s <= segment.duration_s);
        CHECK(cell.time_bounds_s.begin_s <= cell.begin_fraction * segment.duration_s);
        CHECK(cell.time_bounds_s.end_s >= cell.end_fraction * segment.duration_s);
        previous = cell.end_fraction;
        const bool uncertain = cell.occupancy == Occupancy::unresolved ||
                               cell.trend == RangeTrend::possible_stationary;
        CHECK((cell.stop == StopReason::certified) == !uncertain);
        if (cell.stop == StopReason::tolerance)
            CHECK((cell.end_fraction - cell.begin_fraction) * segment.duration_s <=
                  options.tolerance_s);
        unresolved += uncertain;
        depth += cell.stop == StopReason::depth_limit;
        work += cell.stop == StopReason::node_limit;
        capacity += cell.stop == StopReason::capacity_limit;
    }
    CHECK(previous == 1.);
    CHECK(unresolved == summary.unresolved && depth == summary.depth_limited &&
          work == summary.node_limited && capacity == summary.capacity_limited);
}

/**
 * @brief Determine if a dyadic partition cell includes a sample.
 * @param cell Closed interval being checked.
 * @param u Normalized time in [0,1].
 * @return True for membership including either endpoint.
 */
bool contains(const Cell& cell, double u) {
    return cell.begin_fraction <= u && u <= cell.end_fraction;
}

/// @brief Check three contacts, two intervening maxima and full interval coverage.
void many_passes() {
    Partition storage{};
    constexpr RefinementOptions options{1.e-5};
    static_assert(noexcept(refine(repeated, ball, options, storage)));
    const auto r = refine(repeated, ball, options, storage);
    CHECK(r);
    if (!r) return;
    coverage(storage, *r, repeated, options);
    CHECK(r->capacity_limited == 0 && r->node_limited == 0 && r->depth_limited == 0);
    const double offset = std::sqrt(3.) / 12.;
    unsigned visits = 0;
    bool active = false;
    for (const auto& c : std::span{storage}.first(r->used)) {
        if (!active && c.occupancy != Occupancy::outside) ++visits;
        active = c.occupancy != Occupancy::outside;
        for (double t : {.25, .5, .75})
            if (contains(c, t)) {
                CHECK(c.occupancy == Occupancy::inside);
                CHECK(c.trend == RangeTrend::possible_stationary);
            }
        for (double t : {.5 - offset, .5 + offset})
            if (contains(c, t)) {
                CHECK(c.occupancy == Occupancy::outside);
                CHECK(c.trend == RangeTrend::possible_stationary);
            }
    }
    CHECK(visits == 3);
}

/// @brief Check a curved tangency, repeated derivative root, plateau and off-TCA entry.
void special_cases() {
    Partition out{};
    constexpr RefinementOptions options{1.e-4};
    // x(u)=1+12(u-1/2)^2 touches the sphere between two outside endpoints.
    CubicSegment arc{{Vec3{4., 0., 0.}, Vec3{}, Vec3{}, Vec3{4., 0., 0.}}, 2.};
    auto r = refine(arc, Sphere{1.}, options, out);
    CHECK(r);
    if (!r) return;
    coverage(out, *r, arc, options);
    for (const auto& c : std::span{out}.first(r->used))
        if (contains(c, .5)) {
            CHECK(c.occupancy != Occupancy::outside);
            CHECK(c.trend == RangeTrend::possible_stationary);
        }

    // x(u)=2+(2u-1)^3 has zero slope without a sign change.
    arc.control_m = {Vec3{1., 0., 0.}, Vec3{3., 0., 0.}, Vec3{1., 0., 0.}, Vec3{3., 0., 0.}};
    r = refine(arc, ball, options, out);
    CHECK(r && r->used > 1 && r->unresolved > 0 && !r->capacity_limited);
    if (!r) return;
    for (const auto& c : std::span{out}.first(r->used)) {
        CHECK(c.occupancy == Occupancy::outside);
        if (contains(c, .5)) CHECK(c.trend == RangeTrend::possible_stationary);
    }
    arc.control_m.fill({1., 2., 1.});
    r = refine(arc, Box{{1., 2., 1.}}, options, out);
    CHECK(r && r->used == 1 && !r->unresolved);
    CHECK(out[0].trend == RangeTrend::plateau && out[0].occupancy == Occupancy::inside);

    arc.control_m = {Vec3{6., 0., 0.}, Vec3{4., 8., 0.}, Vec3{2., 16., 0.}, Vec3{0., 24., 0.}};
    r = refine(arc, Ellipsoid{{3., 30., 3.}}, options, out);
    CHECK(r);
    if (!r) return;
    coverage(out, *r, arc, options);
    for (const auto& c : std::span{out}.first(r->used)) {
        if (contains(c, 1. / 17.)) {
            CHECK(c.occupancy == Occupancy::outside);
            CHECK(c.trend == RangeTrend::possible_stationary);
        }
        if (contains(c, 25. / 29.)) CHECK(c.occupancy == Occupancy::inside);
    }
}

/// @brief Force each limit independently and verify that the entire domain survives.
void limits() {
    Partition cells{};
    constexpr RefinementOptions normal{1.e-6};
    for (std::size_t size = 1; size <= 25; ++size) {
        auto out = std::span{cells}.first(size);
        auto r = refine(repeated, ball, normal, out);
        CHECK(r && r->used == size && r->capacity_limited > 0);
        if (r) coverage(out, *r, repeated, normal);

        const RefinementOptions limited{1.e-6, 40, size};
        r = refine(repeated, ball, limited, cells);
        CHECK(r && r->node_limited > 0);
        if (r) coverage(cells, *r, repeated, limited);
    }
    const RefinementOptions shallow{1.e-6, 2};
    auto r = refine(repeated, ball, shallow, cells);
    CHECK(r && r->depth_limited > 0 && r->used == 4);
    if (r) coverage(cells, *r, repeated, shallow);
    CHECK(!refine(repeated, ball, normal, {}));
    CHECK(!refine({}, ball, normal, cells));
    CHECK(!refine(repeated, Sphere{0.}, normal, cells));
    CHECK(!refine(repeated, Box{{1., -1., 1.}}, normal, cells));
    CHECK(!refine(repeated, Ellipsoid{{1., 1., 0.}}, normal, cells));
    CHECK(!refine(repeated, ball, {0.}, cells));
    CHECK(!refine(repeated, ball, {1., 100, 2}, cells));
    CHECK(!refine(repeated, ball, {1., 10, 0}, cells));
    CubicSegment invalid = repeated;
    invalid.control_m[2][1] = std::numeric_limits<double>::quiet_NaN();
    CHECK(!refine(invalid, ball, normal, cells));
    invalid.control_m[2][1] = std::numeric_limits<double>::max();
    CHECK(!refine(invalid, ball, normal, cells));
    const int current = std::fegetround();
    if (current != -1 && std::fesetround(FE_DOWNWARD) == 0) {
        CHECK(!refine(repeated, ball, normal, cells));
        CHECK(std::fesetround(current) == 0);
    }
}

/// @brief Check the deepest allowed path and durations at the subnormal boundary.
void extreme_widths() {
    Partition cells{};
    CubicSegment line{{Vec3{}, Vec3{1., 0., 0.}, Vec3{2., 0., 0.}, Vec3{3., 0., 0.}}, 1.};
    const double tiny = std::numeric_limits<double>::denorm_min();
    const RefinementOptions deep{tiny, max_refinement_depth, 1024};
    auto r = refine(line, Sphere{10.}, deep, cells);
    CHECK(r && r->depth_limited == 1 && r->used == max_refinement_depth + 1);
    if (r) coverage(cells, *r, line, deep);
    line.duration_s = 2. * tiny;
    const RefinementOptions short_interval{tiny, 1, 3};
    r = refine(line, Sphere{10.}, short_interval, cells);
    CHECK(r && r->used == 2 && r->depth_limited == 0 && cells[0].stop == StopReason::tolerance);
    if (r) coverage(cells, *r, line, short_interval);
}

/// @brief Compare all affirmative cell statements with exact samples of integer cubics.
void rational_samples() {
    Partition out{};
    constexpr RefinementOptions options{.0002};
    for (int seed = 1; seed <= 35; ++seed) {
        CubicSegment arc{{}, 1.};
        for (int i = 0; i < 12; ++i)
            arc.control_m[std::size_t(i / 3)][std::size_t(i % 3)] =
                double(((seed + 11 * i) * (11 * seed + 7 * i)) % 13 - 6);
        const Volume shapes[] = {Sphere{2.}, Ellipsoid{{2., 4., 2.}}, Box{{2., 4., 2.}}};
        for (int shape = 0; shape < 3; ++shape) {
            auto r = refine(arc, shapes[shape], options, out);
            CHECK(r);
            if (!r) continue;
            coverage(out, *r, arc, options);
            for (int n = 0; n <= 32; ++n) {
                const int m = 32 - n;
                constexpr std::int64_t scale = 32 * 32 * 32;
                std::array<std::int64_t, 3> p{};
                std::int64_t slope = 0;
                for (std::size_t j = 0; j < 3; ++j) {
                    const auto& c = arc.control_m;
                    const int a = int(c[0][j]), b = int(c[1][j]), d = int(c[2][j]),
                              e = int(c[3][j]);
                    p[j] = m * m * m * a + 3 * m * m * n * b + 3 * m * n * n * d + n * n * n * e;
                    slope += p[j] * (m * m * (b - a) + 2 * m * n * (d - b) + n * n * (e - d));
                }
                const auto [x, y, z] = p;
                const bool inside[] = {x * x + y * y + z * z <= 4 * scale * scale,
                                       4 * x * x + y * y + 4 * z * z <= 16 * scale * scale,
                                       std::abs(x) <= 2 * scale && std::abs(y) <= 4 * scale &&
                                           std::abs(z) <= 2 * scale};
                for (const auto& cell : std::span{out}.first(r->used)) {
                    if (!contains(cell, n / 32.)) continue;
                    CHECK(cell.occupancy == Occupancy::unresolved ||
                          (cell.occupancy == Occupancy::inside) == inside[shape]);
                    if (cell.trend == RangeTrend::increasing) CHECK(slope > 0);
                    if (cell.trend == RangeTrend::decreasing) CHECK(slope < 0);
                    if (cell.trend == RangeTrend::plateau) CHECK(slope == 0);
                }
            }
        }
    }
}

} // namespace

/**
 * @brief Run cubic refinement tests.
 * @return Zero on success, nonzero on any failed assertion.
 */
int main() {
    many_passes();
    special_cases();
    limits();
    extreme_widths();
    rational_samples();
    return finish();
}
