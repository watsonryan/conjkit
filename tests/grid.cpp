/**
 * @file grid.cpp
 * @brief Compare a constant-speed analytic encounter across grids, pruning modes and horizons.
 * @author Watson
 */
#include "reporting/subcase.hpp"
#include "../examples/ground_cases.hpp"
#include <cmath>
#include <fstream>
#include <iterator>
using namespace ground_cases;
namespace {
/// @brief Locate each crossing and closest approach independently of the event association.
/// @param c Constant sphere and source spacing.
/// @param mode Choice of broad phase.
void inspect(Case c, orbital_fleet::Mode mode) {
    const auto nominal = ledger(c, 0, 1);
    const screen::Sphere sphere{c.sphere_m};
    const std::vector<std::optional<schedule::Sweep>> shapes(nominal.edges().size() - 1,
                                                             schedule::Sweep{sphere, sphere});
    const auto scan = orbital_fleet::scan({nominal, shapes, {1}, {1.e-6, 40, 4095}, 1}, mode);
    CHECK(scan && scan->pairs.size() == 2);
    if (!scan) return;
    const auto& pair = scan->pairs.at(0);
    const auto& s = pair.detail;
    for (auto local : {false, true}) {
        const auto result = orbital_fleet::minimum(
            pair, nominal, local ? std::optional<std::size_t>{0} : std::nullopt);
        CHECK(result && result->earliest().tai_ns >= epoch - 1000 &&
              result->earliest().tai_ns <= epoch && result->latest().tai_ns >= epoch &&
              result->latest().tai_ns <= epoch + 1000);
    }
    CHECK(!s.limited && s.visits.size() == 1 && s.visits.front().confirmed);
    const auto miss = c.high ? 5. : 250.;
    const double crossing = 1e9 * std::sqrt(c.sphere_m * c.sphere_m - miss * miss) / 15000.;
    for (double time : {-crossing, crossing}) {
        if (std::abs(time) > 1e6 * c.horizon_ms) continue;
        CHECK(std::ranges::any_of(s.cells, [&](const auto& cell) {
            const auto a = nominal.edges()[cell.slab].tai_ns - epoch;
            const auto width = nominal.edges()[cell.slab + 1].tai_ns - epoch - a;
            return cell.occupancy == screen::Occupancy::unresolved &&
                   cell.stop == schedule::Stop::tolerance &&
                   a + width * cell.begin_fraction <= time && a + width * cell.end_fraction >= time;
        }));
    }
}
} // namespace
/// @brief Verify review holds separately from the tight TCA bracket.
/// @param argc Argument count.
/// @param argv Path to the synthetic CDM.
/// @return Nonzero on any incorrect association or missing hold.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream f(argv[1]);
    const std::string bytes{std::istreambuf_iterator<char>{f}, {}};
    if (bytes.empty()) return 3;
    for (double radius : {50., 270., 400.})
        for (int ms : {10, 20, 30, 50})
            for (bool fine : {false, true}) {
                if (radius == 50. && ms != 10) continue;
                Case c{.horizon_ms = ms, .sphere_m = radius, .high = radius == 50., .refine = fine};
                inspect(c, orbital_fleet::Mode::indexed);
                inspect(c, orbital_fleet::Mode::exhaustive);
                const auto result = run(bytes, c);
                CHECK(result.has_value());
                if (!result) continue;
                const auto t = result->observation.event.time;
                const auto lo = t.earliest().tai_ns - epoch, hi = t.latest().tai_ns - epoch;
                std::printf("grid_ms=%d horizon_ms=%d radius_m=%g bracket=[%lld,%lld] "
                            "unresolved=%d unassessed=%zu\n",
                            fine ? 5 : 10, ms, radius, (long long)lo, (long long)hi,
                            result->observation.unresolved, result->unassessed);
                CHECK(-1000 <= lo && lo <= 0 && hi >= 0 && hi <= 1000);
                if (!c.high) CHECK(!result->unassessed && result->ready_for_review());
                c.missing_target = true;
                const auto missing = run(bytes, c);
                CHECK(missing && !missing->ready_for_review() && missing->unassessed);
            }
    report_subcase("f4.horizon", 0, 0);
    return finish();
}
