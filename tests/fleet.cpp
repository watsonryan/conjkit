/**
 * @file fleet.cpp
 * @brief Verify pair inventory, time coverage, chunked execution and retained failures.
 * @author Watson
 */
#include <conjkit/fleet.hpp>
#include "reporting/check.hpp"

#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::fleet;
/// @brief A test trajectory slab, possibly missing.
using State = std::optional<CartesianState>;

/// @brief Construct a one-dimensional initial state in SI.
/// @param x Initial position in meters.
/// @param dx Velocity in meters per second.
/// @return A state directed along the first coordinate axis.
State motion(double x, double dx) {
    return CartesianState{{x, 0, 0}, {dx, 0, 0}};
}

/// @brief Exercise multiple encounters and gaps in both inventory modes.
void coverage() {
    const std::array times{0., 10., 20., 30.};
    const std::array a{motion(10, 1), motion(20, 1), motion(30, 1)};
    const std::array b{motion(5, 2), State{}, motion(35, 0)};
    const std::array c{motion(100, 0), motion(100, 0), motion(100, 0)};
    const std::array tracks{Track{7, a}, Track{2, b}, Track{13, c}};
    const Plan plan{times, tracks, screen::Sphere{1}, std::nullopt};
    std::array<Record, 9> records{};
    auto all = scan(plan, 0, records);
    CHECK(all && all->total == 9 && all->used == 9 && all->next == 9);
    CHECK(all && all->missing == 2 && all->faults == 0 && all->outside == 5 && all->hits == 2);
    CHECK(records[0].primary == 7 && records[0].secondary == 2 && records[0].slab == 0);
    CHECK(records[0].pass && records[0].pass->tca_s == 5 && records[0].pass->miss_m == 0);
    CHECK(records[1].status == Status::gap && !records[1].pass);
    CHECK(records[2].pass && records[2].pass->tca_s == 5);
    CHECK(records[3].secondary == 13 && records[6].primary == 2);
    std::array<Record, 2> chunk{};
    std::size_t cursor = 0;
    while (cursor < records.size()) {
        auto page = scan(plan, cursor, chunk);
        CHECK(page && page->next > cursor && page->used <= chunk.size());
        if (!page || page->next <= cursor) break;
        for (std::size_t i = 0; i < page->used; ++i) {
            const auto& row = records[cursor + i];
            CHECK(row.primary == chunk[i].primary && row.secondary == chunk[i].secondary &&
                  row.slab == chunk[i].slab && row.status == chunk[i].status);
        }
        cursor = page->next;
    }
    CHECK(cursor == records.size());
    auto focus = plan;
    focus.protected_id = 2;
    auto subset = scan(focus, 0, records);
    CHECK(subset && subset->used == 6 && subset->total == 6 && subset->missing == 2);
    CHECK(records[0].primary == 2 && records[0].secondary == 7 && records[3].secondary == 13);
    CHECK(scan(plan, 0, {}) == std::unexpected(Error::no_capacity));
    CHECK(scan(plan, 10, records) == std::unexpected(Error::invalid_cursor));
    CHECK(scan(plan, 9, records)->used == 0);
    focus.protected_id = 999;
    CHECK(!scan(focus, 0, records));
}

/// @brief Reject malformed schedules and preserve arithmetic failures as explicit records.
void invalid() {
    std::array times{0., 1.};
    const std::array a{motion(1, 0)};
    const std::array b{motion(std::numeric_limits<double>::infinity(), -1)};
    std::array tracks{Track{1, a}, Track{2, b}};
    Plan plan{times, tracks, screen::Sphere{1}, {}};
    std::array<Record, 1> output{};
    const auto result = scan(plan, 0, output);
    CHECK(result && result->faults == 1 && output[0].status == Status::fault);
    CHECK(output[0].fault == screen::Error::invalid_motion);
    plan.volume = screen::Sphere{-1};
    CHECK(!scan(plan, 0, output));
    plan.volume = screen::Box{{1, 2, 3}};
    tracks[0].id = 2;
    CHECK(!scan(plan, 0, output));
    tracks[0].id = 1;
    times[1] = 0;
    CHECK(!scan(plan, 0, output));
    times[1] = 1;
    tracks[0].states = {};
    CHECK(!scan(plan, 0, output));
}
} // namespace

/// @brief Run fleet screening regression tests.
/// @return Zero on success, nonzero for invalid input or a failed check.
int main() {
    coverage();
    invalid();
    return finish();
}
