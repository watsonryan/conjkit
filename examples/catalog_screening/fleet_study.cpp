/**
 * @file fleet_study.cpp
 * @brief Reconstruct a synthetic review and expose a new encounter on a replacement trajectory.
 * @author Watson
 */
#include <conjkit/history.hpp>
#include <conjkit/methods.hpp>
#include <conjkit/rescreen.hpp>

#include <array>
#include <cmath>
#include <iostream>

namespace {
using namespace conjkit;

/**
 * @brief Set one constant-velocity state for the ten-second study.
 * @param x Initial X offset from the nominal primary in meters.
 * @param y Initial Y offset in meters.
 * @param vx X velocity in meters per second.
 * @return One slab of input in the same inertial frame as all other tracks.
 */
auto track(double x, double y, double vx) {
    return std::array{std::optional{CartesianState{{7'000'000 + x, y, 0}, {vx, 7500, 0}}}};
}

/**
 * @brief Replay a delivered warning using only evidence received by the study epoch.
 * @return True if the cancellation received later has no effect on this snapshot.
 */
bool replay_warning() {
    constexpr auto profile = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    const auto tca = TcaWindow::point({5'000'000'000});
    ProviderEvent event{};
    event.observation = {1, 2, 54, 1, Instant{-10}, Instant{0}, true, true, false};
    event.screen = ScreenEvidence{profile, Match::yes};
    event.screened_at = Instant{-20};
    event.tca = tca;
    event.miss = *MissMeters::decimal(5, -1);
    event.pc = *Probability::decimal(1, -4);
    const history::Receipt warning{11, 7, event, profile};
    event.observation = {1, 2, 54, 2, Instant{5}, Instant{10}, false, false, true};
    const history::Receipt cancellation{12, 7, event, profile};

    const std::array archive{cancellation, warning};
    const std::array minima{history::Local{{1, 2, 8, 9, 0}, tca}};
    const auto snapshot = history::replay(archive, minima, {.cutoff = {0}, .time_ns = 0});
    if (!snapshot || snapshot->rows.size() != 1) return false;
    const auto& row = snapshot->rows.front();
    return row.receipt.event.observation.can_received && !row.superseded &&
           row.association == history::Association::unique && row.reporting &&
           row.reporting->emergency.match == Match::yes;
}

/**
 * @brief Compare independent integrations for a fixed, illustrative plane distribution.
 * @param miss_m Y separation at closest approach, in meters.
 * @return True if both circular estimates agree to the example tolerance.
 */
bool study_disk(double miss_m) {
    using methods::Method;
    const pc::Plane plane{{miss_m, 0}, 1, 0, 4};
    const std::array requests{methods::Request{Method::disk},
                              methods::Request{Method::foster_circle}};
    std::array<methods::Record, 2> rows{};
    const auto report = methods::evaluate(plane, HardBodyRadius{0.1}, requests, {2, 0}, rows);
    if (!report || report->succeeded != 2) return false;
    const auto disk = std::get<pc::Estimate>(*rows[0].outcome).probability;
    const auto foster = std::get<pc::FosterEstimate>(*rows[1].outcome).probability;
    std::cout << "Nominal disk Pc             " << disk << "\nFoster circle Pc            "
              << foster << '\n';
    return std::abs(disk - foster) < 1e-11 * disk;
}
} // namespace

/**
 * @brief Compare two supplied alternatives against the entire fixed secondary inventory.
 * @return Zero when every expected observation and contact is accounted for.
 */
int main() {
    const auto primary = track(0, 0, 0);
    const auto first = track(-5000, 0.5, 1000);
    const auto second = track(-8000, 4, 1000);
    const auto candidate = track(0, 4, 0);
    const auto dispersion = track(0, 3.75, 0);
    const std::array catalog{fleet::Track{1, primary}, fleet::Track{2, first},
                             fleet::Track{3, second}};
    constexpr std::array edges{0., 10.};
    const fleet::Plan plan{edges, catalog, screen::Sphere{1.}, 1};
    const std::array variants{rescreen::Variant{41, {}, {1, candidate}},
                              rescreen::Variant{42, 41, {1, dispersion}}};
    const auto results = rescreen::scan(plan, variants);
    if (!results || results->nominal.candidates.size() != 1 || results->variants.size() != 2)
        return 1;
    const auto& original = results->nominal.candidates.front();
    if (original.secondary != 2 || original.status != fleet::Status::hit || !original.pass ||
        original.pass->tca_s != 5 || original.pass->miss_m != 0.5)
        return 2;
    if (!replay_warning() || !study_disk(original.pass->miss_m)) return 3;
    std::cout << "Emergency received at cutoff for object " << original.secondary << '\n';
    for (const auto& run : results->variants) {
        if (run.coverage.total != 2 || run.new_hits != 1 || run.retained.size() != 1) return 4;
        const auto& added = run.retained.front().record;
        if (added.secondary != 3 || !added.pass || added.pass->tca_s != 8) return 5;
        std::cout << "Variant " << run.id << " introduces object " << added.secondary << " at "
                  << added.pass->tca_s << " s, miss " << added.pass->miss_m << " m\n";
    }
    return 0;
}
