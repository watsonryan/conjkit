/**
 * @file trajectory_comparison.cpp
 * @brief Screen an already propagated alternative against two synthetic tracks.
 * @author Watson
 */
#include <conjkit/study.hpp>

#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <utility>

namespace {
using namespace conjkit;
namespace st = study;
namespace tr = trajectory;

/// @brief Sample the transfer example at millisecond intervals with independent position errors.
/// @param id A is the protected object. B crosses twice and C passes the shifted track once.
/// @param shifted Use the supplied replacement for A with the maneuver already applied.
/// @return Validated study input with its own revision and synthetic source identity.
st::Checked<st::Product> track(unsigned id, bool shifted = false) {
    tr::NativeProduct path;
    path.object_id = std::array{"A", "B", "C"}.at(id - 1);
    auto& arc = path.segments.emplace_back();
    arc.frame = tr::Frame::gcrf;
    arc.profile = tr::Profile::cubic;
    for (int ms = 0; ms <= 4; ++ms) {
        const Instant time{ms * 1'000'000};
        const double x = id == 2 ? 12. * (ms - 1) * (ms - 3) : id == 3 ? 6. * (ms - 2) : 0.;
        const double vx = id == 2 ? 24000. * (ms - 2) : id == 3 ? 6000. : 0.;
        const double y = 7.5 * ms + (shifted || id == 3 ? 10. : 0.);
        arc.samples.push_back({time, {{7.e6 + x, y, 0.}, {vx, 7500., 0.}}});
        Covariance6 covariance{};
        for (int i = 0; i < 3; ++i)
            covariance[i][i] = .5;
        arc.covariances.push_back({time, arc.frame, covariance});
    }
    st::ProductMetadata record;
    record.id = id;
    record.revision = shifted ? 2 : 1;
    record.created = record.received = Instant{-2'000'000};
    record.expires = Instant{5'000'000};
    record.trusted = true;
    record.source = digest::sha256(shifted ? "A-shifted" : path.object_id);
    record.error = schedule::ErrorBounds{0., 0.};
    record.conditioning = "independent synthetic position errors";
    path.created = record.created;
    return st::Product::from_native(std::move(record), std::move(path));
}
} // namespace

/// @brief Compare 5 m screening visits and inward crossings of the 1 m physical sphere.
/// @return Nonzero if preparation, execution, inventory or analytic checks fail.
int main() {
    using namespace std::chrono_literals;
    st::Campaign campaign;
    for (unsigned id : {1, 2, 3}) {
        auto product = track(id);
        if (!product) return 1;
        campaign.catalog.push_back(std::move(*product));
    }
    auto alternative = track(1, true);
    if (!alternative) return 1;
    campaign.scenarios = {{"coast"},
                          {"shift",
                           st::Role::candidate,
                           "coast",
                           {*alternative},
                           digest::sha256("supplied A replacement")}};
    campaign.protected_id = 1;
    campaign.cutoff = Instant{-1'000'000};
    campaign.window = {{0}, {4'000'000}, tr::Frame::gcrf, 1ms};
    campaign.radius_m = 1.;
    campaign.screen_m = 5.;
    campaign.refinement = {1.e-7, 40, 8191};
    campaign.dependence = st::Dependence::independent;
    const st::Method entries{{methods::Method::ephemeris_pc_evaluate}, true, {.max_step_s = 1.e-5}};
    const auto plan = st::prepare({std::move(campaign), {entries}});
    if (!plan) {
        std::cerr << "Preparation failed at " << plan.error().input << " ("
                  << st::error_name(plan.error().reason) << ")\n";
        return 2;
    }
    st::Workspace work;
    const auto run = st::execute(*plan, work);
    if (!run || !run->complete() || !run->reconciles(*plan) || run->rows.size() != 4) return 3;

    for (const auto& row : run->rows) {
        const auto& duty = plan->duties()[row.duty];
        const auto measurement = row.measurement();
        if (!measurement) return 4;
        const auto* count = std::get_if<st::ExpectedEntryCount>(&*measurement);
        if (!count) return 4;
        const auto visits = run->geometry.at(row.duty).visits.size();
        std::cout << duty.scenario << " A-" << duty.secondary << " visits = " << visits
                  << ", expected entries = " << count->value << '\n';
        const unsigned expected = duty.scenario == "coast" ? (duty.secondary == "B" ? 2 : 0)
                                                           : (duty.secondary == "C" ? 1 : 0);
        const double exact = expected * -std::expm1(-.5);
        if (visits != expected ||
            (expected ? std::abs(count->value - exact) > 1.e-6 : count->value >= 1.e-12))
            return 5;
    }
    return 0;
}
