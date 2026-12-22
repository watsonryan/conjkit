/**
 * @file schedule.cpp
 * @brief Analytic and exact rational checks for time-dependent volume coverage.
 * @author Watson
 */
#include <conjkit/schedule.hpp>

#include "reporting/check.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::schedule;
using screen::Occupancy;
using screen::RangeTrend;

/// @brief One second from a fixed TAI epoch.
constexpr std::array one{Instant{0}, Instant{1'000'000'000}};
/// @brief Default synthetic time tolerance and work limits.
constexpr screen::RefinementOptions opts{1.e-5, 40, 4095};
/// @brief Static one-meter sphere.
const Sweep ball{screen::Sphere{1}, screen::Sphere{1}};

/// @brief Construct exact cubic motion in a plane.
/// @param a First X control in meters.
/// @param b Second X control in meters.
/// @param c Third X control in meters.
/// @param d Fourth X control in meters.
/// @param y Constant Y displacement in meters.
/// @return Exact trajectory with zero interpolation uncertainty.
Motion arc(double a, double b, double c, double d, double y = 0) {
    return {{Vec3{a, y, 0}, Vec3{b, y, 0}, Vec3{c, y, 0}, Vec3{d, y, 0}}, {0., 0.}};
}

/// @brief Run a single closed one-second slab.
/// @param motion Centerline trajectory and uncertainty.
/// @param sweep Volume model over one second.
/// @param options Time and work limits.
/// @return Owned results for the slab.
Study single(const Motion& motion, const Sweep& sweep = ball,
             screen::RefinementOptions options = opts) {
    const std::array input{Slab{motion, sweep}};
    return schedule::scan(one, input, options).value();
}

/// @brief Check all partition counters, coverage and visit membership.
/// @param study Entire result on a valid grid.
/// @param options Work limits for each slab.
void coverage(const Study& study, screen::RefinementOptions options = opts) {
    CHECK(study.boundaries.size() == study.slabs.size() + 1);
    std::size_t next = 0, missing = 0, uncertain = 0, limited = 0, trend = 0;
    for (std::size_t s = 0; s < study.slabs.size(); ++s) {
        const auto& report = study.slabs[s];
        CHECK(report.first_cell == next && report.nodes <= options.max_nodes);
        if (report.status != Status::analyzed) {
            ++missing;
            CHECK(report.count == 0);
            continue;
        }
        CHECK(report.nodes == 2 * report.count - 1);
        double start = 0.;
        for (std::size_t j = 0; j < report.count; ++j) {
            const auto& cell = study.cells[next++];
            CHECK(cell.slab == s && cell.begin_fraction == start && cell.end_fraction > start);
            start = cell.end_fraction;
            uncertain += cell.occupancy == Occupancy::unresolved;
            trend += cell.trend == RangeTrend::possible_stationary;
            limited += cell.stop == Stop::depth_limit || cell.stop == Stop::node_limit;
            if (cell.stop == Stop::certified) {
                CHECK(cell.occupancy != Occupancy::unresolved);
                CHECK(cell.trend != RangeTrend::possible_stationary);
            }
        }
        CHECK(start == 1.);
    }
    CHECK(next == study.cells.size());
    CHECK(study.unavailable == missing && study.limited == limited);
    CHECK(study.uncertain_contact == uncertain && study.uncertain_trend == trend);
    std::vector<int> visits(next), stationary(next);
    for (const auto& visit : study.visits) {
        CHECK(visit.first_cell < visit.end_cell && visit.end_cell <= next);
        for (auto i = visit.first_cell; i < visit.end_cell; ++i)
            ++visits[i];
    }
    for (const auto& range : study.stationary) {
        CHECK(range.first_cell < range.end_cell && range.end_cell <= next);
        for (auto i = range.first_cell; i < range.end_cell; ++i)
            ++stationary[i];
    }
    for (std::size_t i = 0; i < next; ++i) {
        CHECK(visits[i] == int(study.cells[i].occupancy != Occupancy::outside));
        const auto sign = study.cells[i].trend;
        CHECK(stationary[i] ==
              int(sign == RangeTrend::plateau || sign == RangeTrend::possible_stationary));
    }
}

/// @brief Preserve multiple distinct contacts, tangencies, intervals of rest and velocity zeros.
void analytic() {
    auto study = single(arc(-9, 13, -13, 9), {screen::Sphere{.125}, screen::Sphere{.125}});
    coverage(study);
    CHECK(study.visits.size() == 3 && study.stationary.size() == 5);
    CHECK(study.limited == 0);
    for (const auto& visit : study.visits)
        CHECK(visit.confirmed);
    for (const auto& cell : study.cells)
        for (double u : {.25, .5, .75})
            if (cell.begin_fraction <= u && u <= cell.end_fraction) {
                CHECK(cell.occupancy == Occupancy::inside);
                CHECK(cell.trend == RangeTrend::possible_stationary);
            }
    study = single(arc(4, 0, 0, 4));
    coverage(study);
    CHECK(study.visits.size() == 1 && study.stationary.size() == 1);
    for (const auto& cell : study.cells)
        if (cell.begin_fraction <= .5 && .5 <= cell.end_fraction)
            CHECK(cell.occupancy != Occupancy::outside);
    study = single(arc(1, 3, 1, 3));
    CHECK(study.stationary.size() == 1);
    study = single(arc(1, 1, 1, 1));
    coverage(study);
    CHECK(study.visits.size() == 1 && study.visits[0].confirmed);
    CHECK(study.cells.size() == 1 && study.cells[0].trend == RangeTrend::plateau);
}

/// @brief Verify a 180 degree sweep with exact integer rational arithmetic on a dyadic grid.
void rotation() {
    // Constant X=2 m, Y=0. The long Y axis rotates through X while both ends miss.
    for (bool box : {false, true}) {
        const auto shape = box ? screen::Volume{screen::Box{{1, 3, 1}}}
                               : screen::Volume{screen::Ellipsoid{{1, 3, 1}}};
        Sweep sweep{shape, shape};
        sweep.end_frame = {0, 0, 0, 1};
        auto shifted = single(arc(1.1, 1.6, 2.1, 2.6), sweep);
        CHECK(shifted.visits.size() == 1 && shifted.visits[0].confirmed);
        CHECK(!shifted.retain_at_tca());
        auto study = single(arc(2, 2, 2, 2), sweep);
        CHECK(study.retain_at_tca());
        coverage(study);
        CHECK(study.visits.size() == 1 && study.visits[0].confirmed);
        CHECK(study.boundaries.front().after == Occupancy::outside);
        CHECK(study.boundaries.back().before == Occupancy::outside);
        CHECK(study.limited == 0);
        constexpr std::int64_t n = 1024;
        for (std::int64_t j = 0; j <= n; ++j) {
            const auto w = n - j, z = j;
            const auto d = w * w + z * z, x = 2 * (w * w - z * z), y = 4 * w * z;
            const bool hit = box ? std::abs(x) <= d && y <= 3 * d : 9 * x * x + y * y <= 9 * d * d;
            const double u = double(j) / n;
            for (const auto& cell : study.cells)
                if (cell.begin_fraction <= u && u <= cell.end_fraction) {
                    CHECK(hit ? cell.occupancy != Occupancy::outside
                              : cell.occupancy != Occupancy::inside);
                    if (j == n / 2) CHECK(cell.occupancy == Occupancy::inside);
                }
        }
    }
    // Euclidean range increases throughout. The widening cone of acceptance catches the far end.
    const Sweep growing{screen::Ellipsoid{{.5, 1, 1}}, screen::Ellipsoid{{6, 1, 1}}};
    auto study = single(arc(1, 2, 3, 4), growing);
    CHECK(study.stationary.empty());
    CHECK(study.boundaries[0].after == Occupancy::outside);
    CHECK(study.boundaries[1].before == Occupancy::inside);
    CHECK(study.visits.size() == 1 && study.visits[0].confirmed);
    for (const auto& cell : study.cells)
        if (cell.begin_fraction <= .2 && .2 <= cell.end_fraction)
            CHECK(cell.occupancy != Occupancy::outside);
}

/// @brief Check simultaneous 3D rotation, growth and motion using exact rational samples.
void rational_sweep() {
    const Sweep model{screen::Ellipsoid{{1, 2, 4}},
                      screen::Ellipsoid{{2, 1, 1}},
                      {1, 0, 0, 0},
                      {0, .5, -.25, .25}};
    std::size_t contacts = 0, misses = 0, pruned = 0;
    constexpr screen::RefinementOptions options{1.e-3, 20, 255};
    for (int r = -5; r <= 5; ++r)
        for (int s = -4; s <= 4; ++s)
            for (int t = -2; t <= 2; ++t) {
                Motion motion{};
                motion.error = {0., 0.};
                for (int k = 0; k < 4; ++k)
                    motion.control_m[k] = {double(r + k), double(s - k), double(t + k)};
                const auto study = single(motion, model, options);
                const std::array input{Slab{motion, model}};
                const auto indexed = schedule::scan_indexed(one, input, options).value();
                const auto& proof = indexed.slabs.at(0).exclusion;
                pruned += proof.has_value();
                CHECK(!indexed.unavailable &&
                      (proof || indexed.cells.size() == study.cells.size()));
                CHECK(study.unavailable == 0);
                // Scale the quaternion by 32 and positions and lengths by 8.
                // Rotation matrix numerators remain below 2^18 and products below 2^58.
                for (std::int64_t j = 0; j <= 8; ++j) {
                    const auto w = 4 * (8 - j), x = 2 * j, y = -j, z = j;
                    const auto d = w * w + x * x + y * y + z * z;
                    const auto a = 8 + j, b = 16 - j, c = 32 - 3 * j;
                    const auto px = 8 * r + 3 * j, py = 8 * s - 3 * j, pz = 8 * t + 3 * j;
                    const auto X = (d - 2 * y * y - 2 * z * z) * px + 2 * (x * y - w * z) * py +
                                   2 * (x * z + w * y) * pz;
                    const auto Y = 2 * (x * y + w * z) * px + (d - 2 * x * x - 2 * z * z) * py +
                                   2 * (y * z - w * x) * pz;
                    const auto Z = 2 * (x * z - w * y) * px + 2 * (y * z + w * x) * py +
                                   (d - 2 * x * x - 2 * y * y) * pz;
                    const bool hit =
                        X * X * b * b * c * c + Y * Y * a * a * c * c + Z * Z * a * a * b * b <=
                        d * d * a * a * b * b * c * c;
                    hit ? ++contacts : ++misses;
                    if (proof) CHECK(!hit && indexed.visits.empty() && proof->margin_m > 0.);
                    const double u = double(j) / 8;
                    for (const auto& cell : study.cells) {
                        if (u < cell.begin_fraction || u > cell.end_fraction) continue;
                        CHECK(hit ? cell.occupancy != Occupancy::outside
                                  : cell.occupancy != Occupancy::inside);
                        if (cell.trend == RangeTrend::decreasing) CHECK(px - py + pz < 0);
                        if (cell.trend == RangeTrend::increasing) CHECK(px - py + pz > 0);
                        if (px - py + pz == 0) CHECK(cell.trend == RangeTrend::possible_stationary);
                    }
                }
            }
    CHECK(contacts > 100 && misses > 1000 && pruned > 0);
}

/// @brief Distinguish shared endpoint contacts, one-sided impulses and unavailable spans.
void edges_and_gaps() {
    std::array<Instant, 8> edges{};
    for (std::size_t i = 0; i < edges.size(); ++i)
        edges[i] = {static_cast<std::int64_t>(i) * 1'000'000'000};
    const auto outside = arc(8, 8, 8, 8), inside = arc(0, 0, 0, 0);
    std::array input{Slab{arc(4, 3, 2, 1), ball},
                     Slab{arc(1, 2, 3, 4), ball, true},
                     Slab{inside, ball, true},
                     Slab{{}, ball},
                     Slab{inside, ball},
                     Slab{outside, ball, true},
                     Slab{inside, {}}};
    auto study = schedule::scan(edges, input, opts).value();
    coverage(study);
    CHECK(study.slabs[3].status == Status::missing_motion);
    CHECK(study.slabs[6].status == Status::missing_volume);
    CHECK(study.unavailable == 2 && study.retain_at_tca());
    CHECK(study.visits.size() == 3);
    CHECK(study.boundaries[1].impulse && study.boundaries[1].owner == 0);
    CHECK(study.boundaries[1].before == Occupancy::inside &&
          study.boundaries[1].after == Occupancy::inside);
    CHECK(study.boundaries[2].owner == 2 && study.boundaries[2].before == Occupancy::outside);
    CHECK(study.boundaries[3].owner == 2 && !study.boundaries[3].after);
    CHECK(study.boundaries[4].owner == 4 && !study.boundaries[4].before);
    CHECK(study.boundaries[5].owner == 4 && study.boundaries[5].after == Occupancy::outside);
    CHECK(!study.boundaries[6].owner);
    if (study.visits.size() != 3) return;
    CHECK(study.visits.front().confirmed);
    CHECK(study.cells[study.visits.front().first_cell].slab == 0);
    CHECK(study.cells[study.visits.front().end_cell - 1].slab == 1);
}

/// @brief Bound interpolation and rotation uncertainty, including a quartic Hermite extremizer.
void uncertainty() {
    // f(t)=t^2(t-1)^2 has a zero Hermite interpolant and fourth derivative 24.
    auto bound = hermite_error(1., 24., 0., 0., 0.);
    CHECK(bound && bound->position_m >= .0625 && bound->position_m < .06251);
    if (!bound) return;
    CHECK(bound->derivative_m && *bound->derivative_m >= .25);
    auto motion = arc(1.0625, 1.0625, 1.0625, 1.0625);
    CHECK(single(motion).visits.empty());
    motion.error = *bound;
    const screen::RefinementOptions capped{1.e-7, 40, 31};
    auto study = single(motion, ball, capped);
    coverage(study, capped);
    CHECK(!study.visits.empty() && !study.visits[0].confirmed);
    CHECK(study.limited > 0 && study.uncertain_contact == study.cells.size());
    motion = arc(5, 6, 7, 8);
    motion.error = {.1, {}};
    study = single(motion);
    CHECK(study.visits.empty() && study.uncertain_trend == 1 && study.cells.size() == 1);
    CHECK(study.cells[0].stop == Stop::missing_derivative);
    const auto extra = hermite_error(2., 0., .25, .5, .125).value();
    CHECK(extra.position_m >= .625 && *extra.derivative_m >= 3.5);
    auto inflated = ball;
    inflated.dimension_error_m = .5;
    CHECK(!single(arc(1.25, 1.25, 1.25, 1.25), inflated, capped).visits.empty());
    const auto box = screen::Box{{1, 4, 1}};
    Sweep rotated{box, box};
    CHECK(single(arc(1.25, 1.25, 1.25, 1.25), rotated).visits.empty());
    rotated.rotation_error_rad = 1.;
    CHECK(!single(arc(1.25, 1.25, 1.25, 1.25), rotated, capped).visits.empty());
    CHECK(!hermite_error(-1., 1., 0., 0., 0.));
    CHECK(!hermite_error(1., -1., 0., 0., 0.));
    CHECK(!hermite_error(1., 1., 0., 0., std::numeric_limits<double>::quiet_NaN()));
    CHECK(!hermite_error(1.e200, 1., 0., 0., 0.));
}

/// @brief Preserve complete partitions on work limits and account for numerical faults.
void fault_cases() {
    const auto motion = arc(-9, 13, -13, 9);
    for (const auto options :
         std::array{screen::RefinementOptions{1e-7, 0, 100}, screen::RefinementOptions{1e-7, 40, 1},
                    screen::RefinementOptions{1e-7, 40, 4}}) {
        auto study = single(motion, ball, options);
        coverage(study, options);
        CHECK(study.limited > 0 && !study.visits.empty());
        for (const auto& cell : study.cells)
            for (double u : {.25, .5, .75})
                if (cell.begin_fraction <= u && u <= cell.end_fraction)
                    CHECK(cell.occupancy != Occupancy::outside);
    }
    auto invalid = motion;
    invalid.error.position_m = -.1;
    CHECK(single(invalid).slabs[0].status == Status::invalid_motion);
    invalid = motion;
    invalid.control_m[2][1] = std::numeric_limits<double>::infinity();
    CHECK(single(invalid).slabs[0].status == Status::invalid_motion);
    const auto huge = std::numeric_limits<double>::max();
    auto study = single(arc(-huge, huge, huge, huge));
    CHECK(study.slabs[0].status == Status::arithmetic_range && study.cells.empty());
    CHECK(study.unavailable == 1 && !study.boundaries[0].after);
    auto sweep = ball;
    sweep.end_frame = {-1, 0, 0, 0};
    CHECK(single(motion, sweep).slabs[0].status == Status::invalid_volume);
    sweep = ball;
    sweep.dimension_error_m = 1.;
    CHECK(single(motion, sweep).slabs[0].status == Status::invalid_volume);
    sweep = ball;
    sweep.last = screen::Box{{1, 1, 1}};
    CHECK(single(motion, sweep).slabs[0].status == Status::invalid_volume);
    const std::array input{Slab{motion, ball}};
    CHECK(!schedule::scan(one, {}, opts));
    CHECK(!schedule::scan(one, input, {}));
    const std::array bad{Instant{0}, Instant{0}};
    CHECK(!schedule::scan(bad, input, opts));
    const std::array extreme{Instant{std::numeric_limits<std::int64_t>::min()},
                             Instant{std::numeric_limits<std::int64_t>::max()}};
    CHECK(schedule::scan(extreme, input, opts));
    const int original = std::fegetround();
    if (std::fesetround(FE_UPWARD) == 0) {
        CHECK(!schedule::scan(one, input, opts));
        CHECK(!hermite_error(1., 1., 1., 1., 1.));
        CHECK(std::fesetround(original) == 0);
    }
}
/// @brief Pin what a slab and an error bound report when arithmetic leaves the binary64 range.
/// @details A slab whose enclosures are lost is unavailable. It keeps the nodes examined
/// before the loss, contributes no cell and leaves both of its boundary limits unset.
void overflow() {
    const auto huge = std::numeric_limits<double>::max();
    const auto lost = [](const Study& study, std::size_t nodes) {
        const auto& slab = study.slabs[0];
        return slab.status == Status::arithmetic_range && slab.nodes == nodes && slab.count == 0 &&
               !slab.exclusion && study.cells.empty() && study.visits.empty() &&
               study.stationary.empty() && study.unavailable == 1 && !study.boundaries[0].after &&
               !study.boundaries[1].before;
    };
    // The derivative controls overflow before any node is examined.
    CHECK(lost(single(arc(-huge, huge, huge, huge)), 0));
    // A distant fast pass is outside at the root. The product for its range trend overflows.
    const auto far = arc(1.e200, 2.e200, 3.e200, 4.e200);
    CHECK(lost(single(far), 1));
    // The norm of a distant position overflows in the first boundary test of a box.
    const double h = .6 * huge;
    const Motion corner{{Vec3{h, h, h}, Vec3{h, h, h}, Vec3{h, h, h}, Vec3{h, h, h}}, {0., 0.}};
    const Sweep box{screen::Box{{1, 1, 1}}, screen::Box{{1, 1, 1}}};
    CHECK(lost(single(corner, box), 0));
    // A certified exclusion needs no partition. A trend that cannot be enclosed is unknown,
    // and an exact plateau is still a plateau.
    const auto excluded = [](const Motion& motion, const Sweep& sweep, RangeTrend trend) {
        const std::array input{Slab{motion, sweep}};
        const auto study = schedule::scan_indexed(one, input, opts).value();
        const auto& slab = study.slabs[0];
        return slab.status == Status::analyzed && slab.exclusion && slab.nodes == 0 &&
               slab.count == 1 && study.cells.size() == 1 && study.unavailable == 0 &&
               study.cells[0].occupancy == Occupancy::outside &&
               study.cells[0].stop == Stop::excluded && study.cells[0].trend == trend &&
               study.boundaries[0].after == Occupancy::outside &&
               study.boundaries[1].before == Occupancy::outside;
    };
    CHECK(excluded(far, ball, RangeTrend::possible_stationary));
    CHECK(excluded(corner, box, RangeTrend::plateau));
    // A lost slab between two analyzed ones removes only its own cells.
    const std::array edges{Instant{0}, Instant{1'000'000'000}, Instant{2'000'000'000},
                           Instant{3'000'000'000}};
    const auto pass = arc(-9, 13, -13, 9);
    const std::array mixed{Slab{pass, ball}, Slab{far, ball}, Slab{pass, ball}};
    const auto study = schedule::scan(edges, mixed, opts).value();
    CHECK(study.unavailable == 1 && study.cells.size() == 284 && study.visits.size() == 2 &&
          study.stationary.size() == 10);
    CHECK(study.slabs[0].nodes == 283 && study.slabs[0].count == 142 &&
          study.slabs[1].status == Status::arithmetic_range && study.slabs[1].nodes == 1 &&
          study.slabs[1].first_cell == 142 && study.slabs[1].count == 0 &&
          study.slabs[2].first_cell == 142 && study.slabs[2].count == 142);
    CHECK(study.boundaries[1].before == Occupancy::outside && !study.boundaries[1].after &&
          !study.boundaries[2].before && study.boundaries[2].after == Occupancy::outside);
    // Each product and sum of an error bound is checked. A zero factor loses nothing.
    for (const auto& bound :
         {hermite_error(1.e200, 1., 0., 0., 0.), hermite_error(1.e200, 0., 0., 1.e200, 0.),
          hermite_error(1., 1., huge, 0., 0.), hermite_error(1., 0., 0., 0., huge)})
        CHECK(bound == std::unexpected(Error::arithmetic_range));
    const auto wide = hermite_error(1., huge, 0., 0., 0.);
    const double inf = std::numeric_limits<double>::infinity();
    CHECK(wide && wide->position_m == std::nextafter(huge / 384., inf) &&
          wide->derivative_m == std::nextafter(.5 * huge, inf));
    const auto still = hermite_error(huge, 0., 0., 0., 0.);
    CHECK(still && still->position_m == 0. && still->derivative_m == 0.);
}

/// @brief Require outward support, strict signed separation and safe arithmetic fallback.
void certificates() {
    auto run = [](Motion motion, const Sweep& volume = ball) {
        const std::array input{Slab{motion, volume}};
        return schedule::scan_indexed(one, input, opts).value();
    };
    for (double sign : {-1., 1.}) {
        auto m = arc(0., 0., 0., 0.);
        auto set = [&](double x) {
            for (auto& p : m.control_m)
                p[2] = sign * x;
        };
        m.error = {.5, {}};
        for (double x : {std::nextafter(1.5, 0.), 1.5}) {
            set(x);
            auto touching = run(m);
            CHECK(!touching.slabs.at(0).exclusion && !touching.visits.empty());
        }
        set(1.5 + 0x1p-40);
        const auto excluded = run(m);
        const auto proof = excluded.slabs.at(0).exclusion;
        CHECK(proof && proof->negative == (sign < 0.) && proof->axis == 2 && proof->margin_m > 0. &&
              proof->margin_m <= 0x1p-40);
        CHECK(!excluded.retain_at_tca() && excluded.visits.empty());
        m.control_m[1][2] = m.control_m[2][2] = 0.;
        CHECK(!run(m).slabs.at(0).exclusion);
    }
    const auto tiny = std::numeric_limits<double>::denorm_min();
    auto point = arc(tiny, tiny, tiny, tiny);
    const screen::Box small{{tiny, tiny, tiny}};
    CHECK(!run(point, {small, small}).slabs.at(0).exclusion);
    const screen::Box huge{{1e250, 1e250, 1e250}};
    CHECK(!run(point, {huge, huge}).slabs.at(0).exclusion);
    const screen::Box start{{2., 3., 1.}}, stop{{1., 1., 4.}};
    Sweep moving{start, stop};
    moving.dimension_error_m = .5;
    const auto proof = run(arc(8., 8., 8., 8.), moving).slabs.at(0).exclusion;
    CHECK(proof && proof->radius_m >= std::sqrt(2.5 * 2.5 + 3.5 * 3.5 + 4.5 * 4.5));
}

} // namespace

/// @brief Run time-varying geometry and coverage regression checks.
/// @return Zero only on complete success.
int main() {
    CHECK(Study{}.retain_at_tca());
    analytic();
    rotation();
    rational_sweep();
    certificates();
    edges_and_gaps();
    uncertainty();
    fault_cases();
    overflow();
    return finish();
}
