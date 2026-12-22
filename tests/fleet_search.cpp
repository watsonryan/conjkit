/**
 * @file fleet_search.cpp
 * @brief Check all local minima for a pair and for a fleet tile through the installed search.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/fleet_minima.hpp>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>

namespace {
using namespace conjkit;
using namespace std::chrono_literals;
namespace fm = fleet_minima;
namespace tr = trajectory;

/// @brief Offset the sample times to expose loss of nanoseconds in absolute binary64 timestamps.
/// @param seconds Elapsed whole seconds.
/// @return TAI epoch on the fixture's time grid.
constexpr Instant at(int seconds) {
    return {1'800'000'000'034'567'890LL + 1'000'000'000LL * seconds};
}

/// @brief Build two tracks whose relative position is (30, 0, z(t)) in meters on [0, 10] s.
/// @param z Relative height in meters at a time in seconds.
/// @param rate Its derivative in meters per second.
/// @return Normalized cubic tracks sampled at both ends only.
tr::Ledger tracks(const std::function<double(double)>& z,
                  const std::function<double(double)>& rate) {
    tr::NativeProduct a, b;
    a.object_id = "A";
    b.object_id = "B";
    for (auto* body : {&a, &b}) {
        const bool second = body == &b;
        auto& arc = body->segments.emplace_back();
        arc.frame = ReferenceFrame::gcrf;
        arc.profile = tr::Profile::cubic;
        for (int t : {0, 10})
            arc.samples.push_back({at(t),
                                   {{7.e6 + (second ? 30. : 0.), 7500. * t, second ? z(t) : 0.},
                                    {0., 7500., second ? rate(t) : 0.}}});
    }
    const auto bounds = digest::sha256("exact cubic tracks");
    const std::array pair{tr::NativeSource{a, 1, 1, {}, MotionBounds{0., 0.}, bounds},
                          tr::NativeSource{b, 2, 1, {}, MotionBounds{0., 0.}, bounds}};
    return tr::normalize(pair, {at(0), at(10), ReferenceFrame::gcrf, 10s}).value();
}

/// @brief Copy both normalized tracks into fleet slices in roster order.
/// @param ledger Two tracks on one grid.
/// @return One slice per object covering the whole window.
std::vector<fm::Slice> slices(const tr::Ledger& ledger) {
    std::vector<fm::Slice> result;
    const auto grid = ledger.edges();
    for (std::size_t i = 0; i < 2; ++i)
        result.push_back({i, {grid.begin(), grid.end()}, ledger.tracks()[i].arcs});
    return result;
}

/// @brief Report three passes inside one continuous visit to the screening sphere.
void repeated() {
    // z = (t - 2)(t - 5)(t - 8) stays within 100 m of zero between its three roots.
    const auto ledger = tracks([](double t) { return (t - 2) * (t - 5) * (t - 8); },
                               [](double t) { return 3 * t * t - 30 * t + 66; });
    pair_screen::Request pair{};
    pair.sphere.radius_m = 100.;
    const auto local = pair_screen::minima(ledger, pair);
    CHECK(local.gaps.empty() && local.events.size() == 3);
    for (std::size_t i = 0; i < local.events.size(); ++i)
        CHECK(local.events[i].tca == at(2 + 3 * static_cast<int>(i)) &&
              local.events[i].miss_m == 30.);

    const std::array roster{fm::Source{"A", "a.csv", 2., {}, 0., 0},
                            fm::Source{"B", "b.csv", 3., {}, 0., 1}};
    const auto parts = slices(ledger);
    fm::Request request{pair};
    const auto tile = fm::tile_of(at(0), request.tile_ns);
    const auto batch = fm::search(request, roster, parts, tile);
    CHECK(batch.events.size() == 3 && batch.unresolved == 0 && batch.issues.empty() &&
          batch.refined >= 1);
    if (batch.events.size() == 3) {
        const auto& e = batch.events[1];
        CHECK(e.ids == std::array<std::string, 2>{"A", "B"} &&
              e.files == std::array<std::string, 2>{"a.csv", "b.csv"} && e.tca == at(5) &&
              e.miss_m == 30. && e.criteria == std::array{true, true} && e.combined_radius_m == 5.);
    }

    // Two callers sharing one index reach the same merged result as the single call.
    const auto index = fm::Search::make(request, roster, parts, tile);
    CHECK(index);
    if (!index) return;
    std::vector<fm::Batch> shares(2);
    for (std::size_t i = 0; i < index->size(); ++i)
        index->query(i, shares[i % 2]);
    const auto merged = fm::merge(std::move(shares), request.issue_limit);
    CHECK(index->size() == 2 && merged.events.size() == 3 && merged.refined == batch.refined);
    for (std::size_t i = 0; i < 3 && merged.events.size() == 3; ++i)
        CHECK(merged.events[i].tca == batch.events[i].tca);

    // Arcs of one spacecraft never pair, and a later tile owns none of these overlaps.
    const std::array same{fm::Source{"A", "a.csv", 2., {}, 0., 0},
                          fm::Source{"A2", "b.csv", 3., {}, 0., 0}};
    CHECK(fm::search(request, same, parts, tile).events.empty());
    CHECK(fm::search(request, roster, parts, tile + 1).events.empty());
}

/// @brief Omitted group labels and missing or undersized bounds must preserve the 30 m pass.
void defaults() {
    const auto parts =
        slices(tracks([](double t) { return 100. * (t - 5); }, [](double) { return 100.; }));
    std::array roster{fm::Source{.id = "A", .file = "a.csv"},
                      fm::Source{.id = "B", .file = "b.csv"}};
    fm::Request request{};
    request.pair.sphere.radius_m = 100.;
    const auto tile = fm::tile_of(at(0), request.tile_ns);
    const auto one_pass = [&] {
        const auto result = fm::search(request, roster, parts, tile);
        return result.events.size() == 1 && result.events[0].tca == at(5) &&
               result.events[0].miss_m == 30. && result.unresolved == 0;
    };
    CHECK(one_pass());
    roster[0].group = 0;
    roster[1].group = 1;
    CHECK(one_pass());
    request.volumes = true;
    roster[0].box_m = Vec3{50., 50., 50.};
    CHECK(one_pass());
    roster[0].bound_m = 1.;
    CHECK(one_pass());
}

/// @brief Reject malformed inputs before the spatial index can treat them as a clean tile.
void invalid_inputs() {
    auto parts =
        slices(tracks([](double t) { return 100. * (t - 5); }, [](double) { return 100.; }));
    std::array roster{fm::Source{.id = "A", .file = "a.csv"},
                      fm::Source{.id = "B", .file = "b.csv"}};
    fm::Request request{};
    request.pair.sphere.radius_m = 100.;
    const auto tile = fm::tile_of(at(0), request.tile_ns);
    for (int width : {0, -1}) {
        request.tile_ns = width;
        const auto index = fm::Search::make(request, roster, parts, tile);
        CHECK(!index && index.error() == fm::Error::invalid_tile_width);
        const auto result = fm::search(request, roster, {}, tile);
        CHECK(result.unresolved == 1 && result.error == fm::Error::invalid_tile_width);
    }
    request.tile_ns = fm::Request{}.tile_ns;
    request.issue_limit = 0;
    const auto refused = [&](fm::Error expected) {
        const auto result = fm::search(request, roster, parts, tile);
        return result.unresolved == 1 && result.error == expected && result.events.empty();
    };
    {
        const auto index = fm::Search::make(request, roster, parts, tile);
        CHECK(index);
        if (!index) return;
        std::vector<fm::Batch> batches(2);
        index->query(index->size(), batches.back());
        const auto result = fm::merge(std::move(batches), request.issue_limit);
        CHECK(result.error == fm::Error::invalid_index && result.unresolved == 1);
    }
    parts[0].edges.push_back(at(11));
    CHECK(refused(fm::Error::invalid_slice));
    parts[0].edges.pop_back();
    parts[0].edges[1] = at(0);
    CHECK(refused(fm::Error::invalid_slice));
    parts[0].edges[1] = at(11);
    CHECK(refused(fm::Error::invalid_slice));
    parts[0].edges[1] = at(10);
    parts[0].arcs[0].frame = ReferenceFrame::eme2000;
    CHECK(refused(fm::Error::invalid_slice));
    parts[0].arcs[0].frame = ReferenceFrame::gcrf;
    request.pair.sphere.radius_m = -1.;
    CHECK(refused(fm::Error::invalid_request));
    request.pair.sphere.radius_m = 100.;
    request.pair.primary = HardBodyRadius{101.};
    CHECK(refused(fm::Error::invalid_request));
    request.pair.primary.reset();
    roster[0].radius_m = -1.;
    CHECK(refused(fm::Error::invalid_source));
    roster[0].radius_m.reset();
    request.volumes = true;
    CHECK(refused(fm::Error::invalid_volume));
    roster[0].box_m = Vec3{50., 0., 50.};
    CHECK(refused(fm::Error::invalid_volume));
    roster[0].box_m = Vec3{50., std::numeric_limits<double>::infinity(), 50.};
    CHECK(refused(fm::Error::invalid_volume));
    request.volumes = false;
    parts[0].source = roster.size();
    CHECK(refused(fm::Error::invalid_source));
    parts[0].source = 0;
    parts[0].arcs[0].control_m[1][0] = std::numeric_limits<double>::quiet_NaN();
    CHECK(refused(fm::Error::invalid_slice));
    parts[0].arcs.clear();
    CHECK(refused(fm::Error::invalid_slice));
}

/// @brief A spatially disjoint pair must still reject a screen narrower than physical contact.
void contact_radii() {
    const auto parts =
        slices(tracks([](double t) { return 100. * (t - 5); }, [](double) { return 100.; }));
    std::array roster{fm::Source{"A", "a.csv", 4.}, fm::Source{"B", "b.csv", 3.}};
    fm::Request request{};
    request.pair.sphere.radius_m = 6.;
    const auto tile = fm::tile_of(at(0), request.tile_ns);
    const auto rejects = [&](fm::Error expected) {
        const auto result = fm::search(request, roster, parts, tile);
        return result.error == expected && result.unresolved == 1 && result.refined == 0;
    };
    CHECK(rejects(fm::Error::invalid_request));
    roster[0].radius_m = 3.;
    CHECK(fm::Search::make(request, roster, parts, tile));

    // The earlier file uses the primary default and the later file uses the secondary default.
    request.pair.primary = HardBodyRadius{4.};
    request.pair.secondary = HardBodyRadius{2.};
    roster[0].radius_m.reset();
    CHECK(rejects(fm::Error::invalid_request));
    roster[0].radius_m = 3.;
    roster[1].radius_m.reset();
    CHECK(fm::Search::make(request, roster, parts, tile));
    request.pair.secondary = HardBodyRadius{4.};
    CHECK(rejects(fm::Error::invalid_request));
    roster[1].radius_m = 3.;
    CHECK(fm::Search::make(request, roster, parts, tile)); // Both 4 m defaults are overridden.

    // Each screening direction must clear the smallest half width, even with a larger bound.
    request.volumes = true;
    roster[0].box_m = Vec3{6., 7., 5.};
    CHECK(rejects(fm::Error::invalid_volume));
    roster[0].box_m = Vec3{6., 7., 6.};
    CHECK(fm::Search::make(request, roster, parts, tile));
    roster[1].box_m = Vec3{6., 5., 7.};
    CHECK(rejects(fm::Error::invalid_volume));
    roster[0].group = roster[1].group = 0;
    CHECK(fm::Search::make(request, roster, parts, tile));

    // Two alternatives share the largest radius. The next distinct group still matters.
    request.volumes = false;
    std::array alternatives{fm::Source{"X", "x", 2.}, fm::Source{"A", "a", 4., {}, 0., 9},
                            fm::Source{"A", "a2", 4., {}, 0., 9}};
    CHECK(fm::Search::make(request, alternatives, {}, tile));
    alternatives[0].radius_m = 3.;
    CHECK(!fm::Search::make(request, alternatives, {}, tile));

    // Only the final alternative has a box. It must still clear the next largest group.
    request.volumes = true;
    alternatives[2].box_m = Vec3{6., 6., 6.};
    CHECK(!fm::Search::make(request, alternatives, {}, tile));
    alternatives[2].box_m = Vec3{7., 7., 7.};
    CHECK(fm::Search::make(request, alternatives, {}, tile));

    request.volumes = false;
    request.pair.sphere.radius_m = 100.;
    roster[0].group.reset();
    roster[1].radius_m.reset();
    const auto valid = fm::search(request, roster, parts, tile);
    CHECK(valid.events.size() == 1 && valid.events.front().combined_radius_m == 7.);
}

/// @brief Apply each object's own box and keep unresolved overlaps as a bounded sample.
void volumes() {
    const auto ledger =
        tracks([](double t) { return 100. * (t - 5); }, [](double) { return 100.; });
    const auto parts = slices(ledger);
    fm::Request request{};
    request.pair.sphere.radius_m = 100.;
    request.volumes = true;
    const auto tile = fm::tile_of(at(0), request.tile_ns);
    // Only the first object screens. Its 50 m box contains the 30 m pass.
    std::array roster{fm::Source{"A", "a.csv", {}, Vec3{50., 50., 50.}, 100., 0},
                      fm::Source{"B", "b.csv", {}, {}, 0., 1}};
    const auto inside = fm::search(request, roster, parts, tile);
    CHECK(inside.events.size() == 1 && inside.events.front().criteria == std::array{true, false} &&
          !inside.events.front().combined_radius_m);
    roster[0].box_m = Vec3{10., 10., 10.};
    CHECK(fm::search(request, roster, parts, tile).events.empty());

    // A constant 30 m separation has no strict minimum to report.
    const auto flat = tracks([](double) { return 0.; }, [](double) { return 0.; });
    request.volumes = false;
    const auto plateau = fm::search(request, roster, slices(flat), tile);
    CHECK(plateau.events.empty() && plateau.unresolved == 1 && plateau.issues.size() == 1 &&
          plateau.issues.front().reason == pair_screen::Reason::plateau &&
          plateau.issues.front().begin == at(0) && plateau.issues.front().end == at(10));
    request.issue_limit = 0;
    const auto silent = fm::search(request, roster, slices(flat), tile);
    CHECK(silent.unresolved == 1 && silent.issues.empty());

    static_assert(fm::tile_of({0}, 10) == 0 && fm::tile_of({-1}, 10) == -1 &&
                  fm::tile_of({-10}, 10) == -1 && fm::tile_of({-11}, 10) == -2);
}
} // namespace

/// @brief Run the public search checks.
/// @return Nonzero on any failure.
int main() {
    repeated();
    defaults();
    invalid_inputs();
    contact_radii();
    volumes();
    return finish();
}
