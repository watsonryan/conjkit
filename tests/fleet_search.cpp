/**
 * @file fleet_search.cpp
 * @brief Check all local minima for a pair and for a fleet tile through the installed search.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/fleet_minima.hpp>
#include <cmath>
#include <functional>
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
    const fm::Search index(request, roster, parts, tile);
    std::vector<fm::Batch> shares(2);
    for (std::size_t i = 0; i < index.size(); ++i)
        index.query(i, shares[i % 2]);
    const auto merged = fm::merge(std::move(shares), request.issue_limit);
    CHECK(index.size() == 2 && merged.events.size() == 3 && merged.refined == batch.refined);
    for (std::size_t i = 0; i < 3 && merged.events.size() == 3; ++i)
        CHECK(merged.events[i].tca == batch.events[i].tca);

    // Arcs of one spacecraft never pair, and a later tile owns none of these overlaps.
    const std::array same{fm::Source{"A", "a.csv", 2., {}, 0., 0},
                          fm::Source{"A2", "b.csv", 3., {}, 0., 0}};
    CHECK(fm::search(request, same, parts, tile).events.empty());
    CHECK(fm::search(request, roster, parts, tile + 1).events.empty());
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
    volumes();
    return finish();
}
