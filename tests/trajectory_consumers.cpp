/**
 * @file trajectory_consumers.cpp
 * @brief Compare contact and entry-rate coverage against one independent OEM time inventory.
 * @author Watson
 */
#include <conjkit/io/trajectory.hpp>
#include <conjkit/ephemeris.hpp>
#include <conjkit/ephemeris_pc.hpp>
#include "reporting/check.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <numbers>

namespace {
using namespace conjkit;
using namespace std::chrono;

/// @brief Shift all edges one nanosecond past a whole second to detect rounding to a binary64 date.
constexpr auto date = 2024y / July / 2;
/// @brief Fixed offset for this synthetic UTC day.
constexpr std::array changes{io::Offset{date, 37s}};
/// @brief One day of input coverage.
constexpr io::OffsetTable table{changes, 2024y / July / 3};

/// @brief Generate the shifted source timestamp.
/// @param t Elapsed time in the test problem.
/// @return Source UTC.
io::Utc label(nanoseconds t) {
    return {date, t + 1ns};
}

/// @brief Resolve the synthetic epoch independently of the grid constructor.
/// @param t Elapsed time.
/// @return TAI instant at that offset.
Instant at(nanoseconds t) {
    return label(t).to_tai(37s).value();
}

/// @brief All physical state samples coincide. LINEAR velocities deliberately disagree.
/// @param secondary Select the offset grids with incomplete covariance coverage.
/// @return A ten-second source record with independent position and covariance grids.
io::Oem product(bool secondary) {
    io::Oem out{};
    out.object_id = secondary ? "S" : "P";
    auto& s = out.segments.emplace_back();
    s.frame = io::Frame::gcrf;
    s.start = label(0s);
    s.stop = label(10s);
    s.interpolation = secondary ? "LINEAR" : "HERMITE";
    s.degree = secondary ? 1 : 3;
    if (secondary) {
        s.usable_start = label(2s);
        s.usable_stop = label(8s);
    }
    for (auto t : {0s, secondary ? 6s : 4s, 10s}) {
        const double speed = secondary ? (t == 0s ? -3. : 4.) : 0.;
        s.samples.push_back({label(t), {{7e6, 0., 0.}, {speed, 0., 0.}}});
    }
    for (auto t : {secondary ? 3s : 0s, 5s, secondary ? 7s : 10s}) {
        if (secondary && t == 5s) continue;
        auto& q = s.covariances.emplace_back();
        q.epoch = label(t);
        q.frame = s.frame;
        for (unsigned i = 0; i < 6; ++i)
            q.matrix_si[i][i] = .5;
    }
    return out;
}

/// @brief Compare the exact grid, original source indices, models and amount of computable flux.
/// @param clipped Limit the request to the common covariance region.
void compare_domains(bool clipped) {
    const auto a = product(false), b = product(true);
    std::array sources{trajectory::Source{a, 91, 2}, trajectory::Source{b, 82, 3}};
    trajectory::Request req{at(clipped ? 3s : 0s), at(clipped ? 7s : 10s), io::Frame::gcrf, 6s, 10,
                            {at(3500ms)}};
    const auto ledger = trajectory::normalize(sources, table, req);
    const std::array edges{at(0s), at(2s), at(3s), at(3500ms), at(4s),
                           at(5s), at(6s), at(7s), at(8s),     at(10s)};
    const auto expected =
        std::span<const Instant>(edges).subspan(clipped ? 2 : 0, clipped ? 6 : 10);
    CHECK(ledger && std::ranges::equal(ledger->edges(), expected));
    if (!ledger || ledger->edges().size() != expected.size()) return;
    std::array<ephemeris::Interval, 9> rows{};
    std::array<screen::Cell, 128> cells{};
    const auto geom = ephemeris::contacts(*ledger, screen::Sphere{1.}, {1e-4}, rows, cells);
    ephemeris_pc::Options options{};
    options.max_spacing = req.max_spacing;
    options.max_intervals = req.max_intervals;
    options.integration.max_step_s = .25;
    const auto report = ephemeris_pc::evaluate(*ledger, 1., encounter::Independent{}, options);
    const auto count = expected.size() - 1;
    CHECK(geom && report && geom->intervals == count && report->segments.size() == count);
    if (!geom || !report || geom->intervals != count || report->segments.size() != count) return;
    CHECK(geom->identity == ledger->identity() && report->identity == ledger->identity());
    CHECK(report->primary == 91 && report->secondary == 82);
    CHECK(geom->unavailable == (clipped ? 0u : 2u) && report->unavailable == (clipped ? 0u : 4u));
    // For stationary isotropic relative covariance I6, integrate the density
    // on the unit sphere times the inward half-normal first moment.
    const double flux = std::exp(-.5) / std::numbers::pi;
    CHECK(std::abs(report->covered_nc - 4. * flux) < 1.e-12);
    if (clipped) {
        CHECK(report->total && std::abs(report->total->nc - 4. * flux) < 1.e-12 &&
              !report->total->pc);
        CHECK(!report->curve.empty());
    } else {
        CHECK(!report->total && report->curve.empty() && report->passages.empty());
    }
    for (std::size_t i = 0; i < count; ++i) {
        const auto lo = expected[i], hi = expected[i + 1];
        const auto& row = rows[i];
        const auto& seg = report->segments[i];
        const auto& p = ledger->tracks()[0].arcs[i];
        const auto& q = ledger->tracks()[1].arcs[i];
        CHECK(row.begin == lo && row.end == hi && seg.begin == lo && seg.end == hi);
        CHECK(seg.geometry_status[0] == p.status && seg.geometry_status[1] == q.status);
        CHECK(seg.covariance_status[0] == p.covariance_status &&
              seg.covariance_status[1] == q.covariance_status);
        CHECK(p.segment == 0 && q.segment == 0 && p.state.first == (lo < at(4s) ? 0u : 1u) &&
              q.state.first == (lo < at(6s) ? 0u : 1u));
        CHECK(p.profile == trajectory::Profile::cubic && q.profile == trajectory::Profile::linear &&
              p.degree == 3 && q.degree == 1);
        CHECK(p.covariance.first == (lo < at(5s) ? 0u : 1u));
        if (lo < at(2s) || hi > at(8s)) {
            CHECK(row.status == ephemeris::Status::outside_usable_window && !row.refinement &&
                  !seg.history);
            continue;
        }
        CHECK(row.status == ephemeris::Status::refined && row.refinement && row.motion);
        if (row.refinement && row.motion) {
            for (const auto& point : row.motion->control_m)
                CHECK(point == Vec3{});
            CHECK(row.refinement->used &&
                  cells[row.first_cell].occupancy == screen::Occupancy::inside);
        }
        if (lo < at(3s) || hi > at(7s)) {
            CHECK(seg.status == ephemeris_pc::Status::missing_covariance && !seg.history);
            continue;
        }
        CHECK(q.covariance.begin == at(3s) && q.covariance.end == at(7s) &&
              q.covariance.first == 0);
        CHECK(seg.status == ephemeris_pc::Status::integrated && seg.history &&
              !seg.history->samples.empty());
        const double dt = static_cast<double>(hi.tai_ns - lo.tai_ns) / 1.e9;
        CHECK(seg.history && std::abs(seg.history->evidence.nc - dt * flux) < 1.e-12);
    }
    req.expected_identity = ledger->identity();
    ++sources[1].revision;
    CHECK(trajectory::normalize(sources, table, req) == std::unexpected(trajectory::Error::stale));
}
} // namespace

/// @brief Exercise full and truncated support on identical state and covariance data.
/// @return Nonzero if any geometry or rate assertion fails.
int main() {
    compare_domains(false);
    compare_domains(true);
    return finish();
}
