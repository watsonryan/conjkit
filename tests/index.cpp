/**
 * @file index.cpp
 * @brief Differential fleet tests and optional local timing harness.
 * @author Watson
 */
#include "reporting/fail_fast.hpp"
#include <conjkit/index.hpp>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <limits>
#include <string_view>
#include <iostream>
#include <random>
#include <tuple>

namespace {
using namespace conjkit;
/// @brief One stored state or gap.
using Slot = std::optional<CartesianState>;
/// @brief Source of elapsed wall time.
using Clock = std::chrono::steady_clock;

/// @brief Owning storage for a synthetic fleet with stable row spans.
struct Catalog {
    std::vector<double> edges;           ///< Time edges in seconds.
    std::vector<std::vector<Slot>> data; ///< Slab-start states in SI units.
    std::vector<fleet::Track> tracks;    ///< Stable track views.
    /// @brief Create separated stationary tracks on a regular time grid.
    /// @param n Number of tracks.
    /// @param slabs Number of time intervals of one second each.
    Catalog(std::size_t n, std::size_t slabs)
        : edges(slabs + 1), data(n, std::vector<Slot>(slabs)) {
        for (std::size_t i = 0; i <= slabs; ++i)
            edges[i] = double(i);
        for (std::size_t i = 0; i < n; ++i) {
            for (auto& s : data[i])
                s = CartesianState{{double(i) * 100, 0, 0}, {}};
            tracks.push_back({i + 1, data[i]});
        }
    }
    /// @brief Borrow a plan spanning the complete catalog.
    /// @param volume Screening dimensions in meters.
    /// @return All-pairs fleet snapshot.
    fleet::Plan plan(screen::Volume volume = screen::Sphere{1}) const {
        return {edges, tracks, volume, {}};
    }
};

/// @brief Identify a record regardless of output ordering.
/// @param row Pair-slab record.
/// @return Ordered IDs and slab offset.
auto key(const fleet::Record& row) {
    return std::tuple{row.primary, row.secondary, row.slab};
}

/// @brief Compare closed time intervals exactly.
/// @param a First interval in seconds.
/// @param b Second interval in seconds.
/// @return True for equal endpoints.
bool same(screen::Window a, screen::Window b) {
    return a.begin_s == b.begin_s && a.end_s == b.end_s;
}

/// @brief Compare every retained field and coverage count with exhaustive fleet traversal.
/// @param plan Complete test inventory.
/// @return Verified index counts.
index::Coverage compare(const fleet::Plan& plan) {
    auto r = index::scan(plan);
    CHECK(r);
    auto c = r->coverage;
    auto& rows = r->candidates;
    std::vector<fleet::Record> truth(c.total);
    auto page = fleet::scan(plan, 0, truth);
    CHECK(page && page->total == c.total && page->used == c.total);
    CHECK(c.total == c.tested + c.pruned && c.pruned <= c.outside);
    CHECK(c.hits == page->hits && c.outside == page->outside && c.faults == page->faults);
    CHECK(c.unresolved == page->unresolved && c.missing == page->missing);
    CHECK(rows.size() == c.total - c.outside);
    std::ranges::sort(rows, {}, key);
    std::ranges::sort(truth, {}, key);
    std::size_t i = 0;
    for (const auto& t : truth) {
        if (t.status == fleet::Status::outside) continue;
        CHECK(i < rows.size());
        const auto& a = rows[i++];
        CHECK(key(a) == key(t) && a.status == t.status && a.fault == t.fault);
        CHECK(bool(a.pass) == bool(t.pass));
        if (!t.pass) continue;
        auto x = *a.pass, y = *t.pass;
        CHECK(x.tca_s == y.tca_s && x.miss_m == y.miss_m && x.plateau == y.plateau);
        CHECK(x.contact == y.contact && same(x.closest_window, y.closest_window));
        CHECK(bool(x.window) == bool(y.window) && (!x.window || same(*x.window, *y.window)));
    }
    CHECK(i == rows.size());
    return c;
}

/// @brief Check structural rejection without exposing partial results.
/// @param p Malformed test plan.
void reject(fleet::Plan p) {
    fleet::Record one{};
    auto a = fleet::scan(p, 0, {&one, 1});
    auto b = index::scan(p);
    CHECK(!a && !b && a.error() == b.error());
}

/// @brief Exercise structural faults, motion faults, gaps and closed boundaries.
void edges() {
    Catalog c(8, 3);
    auto p = c.plan();
    CHECK(compare(p).pruned == 84);
    p.protected_id = 4;
    CHECK(compare(p).pruned == 21);
    p.protected_id = 42;
    reject(p);
    reject(c.plan(screen::Sphere{-1}));
    c.edges[1] = 0;
    reject(c.plan());
    c.edges[1] = 1;
    c.tracks[7].id = 2;
    reject(c.plan());
    c.tracks[7].id = 8;
    c.data[1][0] = CartesianState{{101, 0, 0}, {-100, 0, 0}};
    c.data[1][1] = CartesianState{{0.6, 0.8, 0}, {}};
    c.data[1][2] = CartesianState{{-100, 0, 0}, {200, 0, 0}};
    c.data[2][0] = {};
    c.data[3][0] = {};
    c.data[4][0]->velocity_mps[2] = 1e-250;
    c.data[5][0]->position_m[2] = std::numeric_limits<double>::quiet_NaN();
    c.data[6][0]->position_m[0] = 1e308;
    c.data[7][0]->position_m[0] = -1e308;
    std::reverse(c.tracks.begin(), c.tracks.end());
    auto stats = compare(c.plan());
    CHECK(stats.missing == 13 && stats.faults && stats.unresolved && stats.hits);
    for (auto& t : c.tracks) {
        auto query = c.plan();
        query.protected_id = t.id;
        compare(query);
    }
    CHECK(compare(c.plan(screen::Sphere{1e-250})).pruned == 0);
    CHECK(compare(c.plan(screen::Box{{1, 1, 1}})).hits >= 2);
    c.edges.back() = 0x1p30;
    compare(c.plan());
    CHECK(std::fesetround(FE_DOWNWARD) == 0);
    auto unsupported = compare(c.plan());
    CHECK(unsupported.pruned == 0 && unsupported.faults + unsupported.missing == unsupported.total);
    CHECK(std::fesetround(FE_TONEAREST) == 0);
    Catalog dense(100, 2);
    for (auto& track : dense.data)
        for (auto& slot : track)
            slot = CartesianState{};
    CHECK(compare(dense.plan()).hits == 9900);
}

/// @brief Cover varied densities, cancellation, unordered IDs and several shapes.
void differential() {
    std::mt19937_64 random(713);
    for (int trial = 0; trial < 24; ++trial) {
        Catalog c(32, 4);
        std::shuffle(c.tracks.begin(), c.tracks.end(), random);
        for (auto& track : c.data)
            for (auto& s : track) {
                for (int k = 0; k < 3; ++k) {
                    double scale = trial % 2 ? 1000 : 5;
                    s->position_m[k] = (trial % 3 ? 0 : 0x1p39) +
                                       scale * std::uniform_real_distribution<>(-1, 1)(random);
                    s->velocity_mps[k] = std::uniform_real_distribution<>(-10, 10)(random);
                }
                if (random() % 47 == 0) s.reset();
            }
        for (auto shape : std::array<screen::Volume, 3>{screen::Sphere{2}, screen::Box{{1, 2, 4}},
                                                        screen::Ellipsoid{{1, 3, 5}}}) {
            auto p = c.plan(shape);
            compare(p);
            p.protected_id = c.tracks[trial].id;
            compare(p);
        }
    }
    for (int trial = 0; trial < 80; ++trial) {
        Catalog c(16, 1);
        c.edges[1] = std::ldexp(1., int(random() % 121) - 100);
        Vec3 axes{};
        for (double& x : axes)
            x = std::ldexp(1., int(random() % 61) - 20);
        for (auto& track : c.data) {
            auto& s = *track.front();
            for (int k = 0; k < 3; ++k) {
                double x = std::ldexp(1., int(random() % 141) - 100);
                double v = std::ldexp(1., int(random() % 61) - 40);
                s.position_m[k] = random() % 2 ? x : -x;
                s.velocity_mps[k] = random() % 2 ? v : -v;
            }
        }
        compare(c.plan(screen::Ellipsoid{axes}));
        compare(c.plan(screen::Box{axes}));
        compare(c.plan(screen::Sphere{axes[0]}));
    }
    Catalog limits(6, 1);
    limits.edges[1] = 0x1p20;
    for (std::size_t i = 0; i < 6; ++i) {
        auto& s = *limits.data[i][0];
        s.position_m[0] = (i % 2 ? 1 : -1) * 0x1p40;
        s.velocity_mps[0] = std::nextafter(0x1p-40, 1.) * (1 + i);
        s.velocity_mps[1] = i % 2 ? 0x1p20 : -0x1p20;
    }
    compare(limits.plan(screen::Ellipsoid{{0x1p-20, 1, 0x1p40}}));
    compare(limits.plan(screen::Box{{0x1p-20, 1, 0x1p40}}));
    Catalog small(2, 1);
    small.data[0][0]->velocity_mps[0] = 0x1p-40;
    small.data[1][0]->velocity_mps[0] = std::nextafter(0x1p-40, 1.);
    small.edges.back() = std::numeric_limits<double>::denorm_min();
    CHECK(compare(small.plan(screen::Ellipsoid{{1, 1, 0x1p40}})).pruned == 1);
    small.data[1][0]->velocity_mps[0] = std::nextafter(0x1p-40, 0.);
    CHECK(compare(small.plan()).pruned == 0);
}

/// @brief Build a stationary cubic with a supplied uniform position uncertainty.
/// @param x Absolute position on the first axis in meters.
/// @param error Position uncertainty in meters.
/// @return Independent closed cubic segment.
index::Cubic constant(double x, double error = 0.) {
    index::Cubic result{};
    result.control_m.fill(Vec3{x, 0., 0.});
    result.error = {error, 0.};
    return result;
}

/// @brief Preserve full control hulls, gaps, faults and uncertainty across all three shapes.
void bounded_cases() {
    using Arc = std::optional<index::Cubic>;
    std::array<Instant, 2> times{{{0}, {1'000'000'000}}};
    std::array<Arc, 1> a{constant(0.)}, b{constant(100.)}, gap{};
    std::array tracks{index::BoundedTrack{5, a}, index::BoundedTrack{3, b},
                      index::BoundedTrack{7, gap}};
    constexpr screen::RefinementOptions refine{1e-4, 20, 4095};
    for (auto volume : std::array<screen::Volume, 3>{screen::Sphere{1.}, screen::Box{{1., 2., 3.}},
                                                     screen::Ellipsoid{{1., 2., 3.}}}) {
        index::BoundedPlan p{times, tracks, volume, {}};
        b[0] = constant(100.);
        auto result = index::bounded(p, refine).value();
        CHECK(result.coverage.total == 3 && result.coverage.pruned == 1);
        CHECK(result.coverage.tested == 2 && result.coverage.missing == 2);
        CHECK(result.candidates.size() == 2);
        for (const auto& candidate : result.candidates) {
            CHECK(candidate.status == fleet::Status::gap);
            CHECK(candidate.detail.unavailable == 1);
        }
        p.protected_id = 3;
        b[0] = constant(4.);
        b[0]->impulse_at_start = true;
        b[0]->control_m[1][0] = b[0]->control_m[2][0] = -4.;
        result = index::bounded(p, refine).value();
        CHECK(result.coverage.total == 2 && result.coverage.hits == 1);
        CHECK(result.coverage.pruned == 0 && result.coverage.missing == 1);
        CHECK(result.candidates.size() == 2 && result.candidates.front().primary == 3);
        CHECK(result.candidates.front().detail.boundaries.front().impulse);
        b[0] = constant(3., 2.);
        b[0]->error.derivative_m.reset();
        result = index::bounded(p, refine).value();
        CHECK(result.coverage.unresolved == 1 && !result.coverage.pruned);
        b[0] = constant(1.);
        result = index::bounded(p, refine).value();
        CHECK(result.coverage.hits == 1 && !result.coverage.pruned);
        b[0] = constant(4.);
        b[0]->control_m[1][0] = 0.;
        result = index::bounded(p, refine).value();
        CHECK(result.coverage.outside == 1 && result.coverage.tested == 2);
        result = index::bounded(p, {1e-9, 0, 1}).value();
        CHECK(result.coverage.unresolved == 1 && result.candidates.size() == 2);
        b[0] = constant(1e9, -1.);
        CHECK(index::bounded(p, refine)->coverage.faults == 1);
        b[0] = constant(1e9);
        b[0]->error.derivative_m = std::numeric_limits<double>::infinity();
        CHECK(index::bounded(p, refine)->coverage.faults == 1);
        b[0] = constant(1e9);
        b[0]->control_m[2][1] = std::numeric_limits<double>::quiet_NaN();
        CHECK(index::bounded(p, refine)->coverage.faults == 1);
    }
    b[0] = constant(1.);
    a[0] = constant(-0x1p-54);
    index::BoundedPlan plan{times, tracks, screen::Sphere{1.}, 5};
    CHECK(index::bounded(plan, refine)->coverage.unresolved == 1);
    CHECK(!index::bounded(plan, {}));
    a[0] = constant(-std::numeric_limits<double>::max());
    b[0] = constant(std::numeric_limits<double>::max());
    CHECK(index::bounded(plan, refine)->coverage.faults == 1);
    plan.volume = screen::Sphere{0.};
    CHECK(!index::bounded(plan, refine));
    plan.volume = screen::Sphere{1.};
    const int initial_mode = std::fegetround();
    if (std::fesetround(FE_DOWNWARD) == 0) {
        const auto invalid = index::bounded(plan, refine);
        CHECK(!invalid && std::get<schedule::Error>(invalid.error()) ==
                              schedule::Error::unsupported_environment);
        CHECK(std::fesetround(initial_mode) == 0);
    }
    times[1] = times[0];
    CHECK(!index::bounded(plan, refine));
    times[1] = {1};
    plan.protected_id = 100;
    CHECK(!index::bounded(plan, refine));
    plan.protected_id = {};
    tracks[0].id = tracks[1].id;
    CHECK(!index::bounded(plan, refine));
}

/// @brief Counter-rotating LEO tracks cross 0.1 s before a shared 120 s boundary.
void bounded_kepler() {
    constexpr double r = 7278000., mu = 3.986004418e14, step = 120., tca = 119.9;
    const double n = std::sqrt(mu / (r * r * r));
    auto state = [&](double t, double sign) {
        const double angle = sign * n * (t - tca);
        const double x = r * std::cos(angle), y = r * std::sin(angle);
        return CartesianState{{x, y, 0.}, {-sign * n * y, sign * n * x, 0.}};
    };
    const std::array edges{0., step, 2 * step};
    const std::array<Instant, 3> times{{{0}, {120'000'000'000}, {240'000'000'000}}};
    std::array<std::array<Slot, 2>, 2> linear{};
    std::array<std::array<std::optional<index::Cubic>, 2>, 2> curves{};
    CHECK(r * n * n * n * n < 8.5e-6);
    const auto bound = schedule::hermite_error(step, 8.5e-6, 5e-6, 5e-9, 5e-6).value();
    for (unsigned i = 0; i < 2; ++i) {
        for (unsigned j = 0; j < 2; ++j) {
            const double sign = i ? 1. : -1.;
            const auto start = state(edges[j], sign), end = state(edges[j + 1], sign);
            linear[i][j] = start;
            auto& arc = curves[i][j].emplace();
            arc.error = bound;
            auto& c = arc.control_m;
            c[0] = start.position_m;
            c[3] = end.position_m;
            for (unsigned k = 0; k < 3; ++k) {
                c[1][k] = std::fma(step / 3, start.velocity_mps[k], c[0][k]);
                c[2][k] = std::fma(-step / 3, end.velocity_mps[k], c[3][k]);
            }
        }
    }
    const screen::Volume sphere = screen::Sphere{1000.};
    const std::array lines{fleet::Track{1, linear[0]}, fleet::Track{2, linear[1]}};
    CHECK(index::scan({edges, lines, sphere, {}})->coverage.outside == 2);
    const std::array tracks{index::BoundedTrack{1, curves[0]}, index::BoundedTrack{2, curves[1]}};
    const auto result = index::bounded({times, tracks, sphere, {}}, {1e-4, 40, 8191}).value();
    CHECK(result.coverage.hits == 1 && result.coverage.outside == 1);
    CHECK(result.candidates.size() == 1 && result.candidates.front().slab == 0);
    const auto& detail = result.candidates.front().detail;
    CHECK(!detail.unavailable && detail.visits.size() == 1 && detail.visits[0].confirmed);
    CHECK(detail.cells[detail.visits[0].first_cell].begin_fraction * step <= tca);
    CHECK(detail.cells[detail.visits[0].end_cell - 1].end_fraction * step >= tca);
}

/// @brief Time complete indexed and paged exhaustive traversals on the same snapshot.
/// @param n Number of tracks.
/// @param dense Use overlapping bounds for every track.
/// @param primary Select one protected ID.
void benchmark(std::size_t n, bool dense, bool primary) {
    Catalog c(n, 1);
    for (std::size_t i = 0; i < n; ++i) {
        auto& s = *c.data[i][0];
        s.position_m[0] = dense ? 0 : 100. * (i / 2);
        s.velocity_mps[1] = double(i % 5) * 0.125;
    }
    auto p = c.plan();
    if (primary) p.protected_id = n / 2;
    std::vector<fleet::Record> buffer(4096);
    auto start = Clock::now();
    auto r = index::scan(p);
    auto mid = Clock::now();
    CHECK(r);
    std::size_t cursor = 0, kept = 0;
    do {
        auto page = fleet::scan(p, cursor, buffer);
        CHECK(page);
        kept += page->used - page->outside;
        cursor = page->next;
        if (cursor == page->total) break;
    } while (true);
    auto finish = Clock::now();
    CHECK(kept == r->candidates.size() && cursor == r->coverage.total);
    using Ms = std::chrono::duration<double, std::milli>;
    std::cout << n << " tracks, dense=" << dense << ", primary=" << primary << ", retained=" << kept
              << ", pruned=" << r->coverage.pruned << ", index ms=" << Ms(mid - start).count()
              << ", exhaustive ms=" << Ms(finish - mid).count() << '\n';
}
} // namespace

/// @brief Run correctness checks and optionally the timing harness.
/// @param argc Argument count including executable.
/// @param argv Supply --benchmark for local timings.
/// @return Zero on success.
int main(int argc, char** argv) {
    edges();
    differential();
    bounded_cases();
    bounded_kepler();
    if (argc == 2 && std::string_view(argv[1]) == "--benchmark") {
        benchmark(1200, false, false);
        benchmark(12000, false, true);
        benchmark(300, true, false);
    }
}
