/**
 * @file recoil.cpp
 * @brief Check an in-memory ensemble against constant antenna radiation recoil.
 * @author Watson
 */
#include <conjkit/astro.hpp>
#include <astroforces/forces/surface/antenna_thrust/antenna_thrust_perturbation.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <utility>

namespace {
using namespace std::chrono_literals;
using namespace conjkit;
namespace af = astroforces::forces;
namespace mc = trajectory_mc;

/// @brief TAI epoch at 2020-01-01 00:00:00 UTC, within a fixed-offset test interval.
constexpr Instant center{1'577'836'837'000'000'000};

/// @brief Offset the reference instant by a small whole number of SI seconds.
/// @param seconds Signed offset from the reference instant.
/// @return TAI instant on the test grid.
constexpr Instant at(int seconds) {
    return {center.tai_ns + 1'000'000'000LL * seconds};
}

/// @brief Stop the test on the first violated contract, including in release builds.
/// @param condition Property required by the test.
/// @param message Failure description.
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

/// @brief A body-fixed antenna pointing along inertial +Z. The force has no central component.
/// @param watts Transmitted power in watts.
/// @return The single-term force model.
std::shared_ptr<const astroforces::Model> recoil(double watts) {
    astroforces::Config forces;
    using Antenna = af::AntennaThrustAccelerationModel;
    forces.add("recoil", std::make_unique<af::AntennaThrustPerturbationModel>(Antenna{
                             {.transmit_power_w = watts,
                              .direction_mode = af::AntennaThrustDirectionMode::BodyFixed}}));
    auto model = astroforces::Model::load(std::move(forces));
    if (!model) throw std::runtime_error(model.error().message);
    return std::make_shared<const astroforces::Model>(std::move(*model));
}

/// @brief Set up two crossing paths with state uncertainty and a shared mass error.
/// @return Four-second propagation plan around the reference instant.
astro::Plan crossing() {
    astro::Plan plan;
    plan.epochs = {at(-2), center, at(2)};
    plan.max_spacing = 2s;
    plan.solver = {.rtol = 1e-10, .atol = 1e-12, .max_step_s = 1.0, .max_steps = 500};
    plan.utc = [](Instant origin, double elapsed_s) -> std::optional<astroforces::core::Epoch> {
        const double t = (origin.tai_ns - center.tai_ns) * 1e-9 + elapsed_s;
        if (t < -4 || t > 2) return std::nullopt;
        return astroforces::core::Epoch{1'577'836'800.0 + t};
    };
    for (std::size_t i = 0; i < 2; ++i) {
        auto& object = plan.objects[i];
        object.id = i + 1;
        object.revision = 1;
        object.name = i ? "secondary" : "primary";
        object.frame = ReferenceFrame::gcrf;
        object.epoch = i ? at(-4) : at(-1);
        object.bounds = {1e-6, 1e-6};
        object.bounds_provenance = digest::sha256("synthetic quadratic recoil, 1 um test budget");
        object.sample = [i, model = recoil(i ? 80 : 120)](const mc::Draw& draw) {
            require(draw.normal.size() == 2, "expected two independent modes");
            const double dx = i ? 1.0 + 0.25 * std::tanh(draw.normal[0]) : 0.0;
            const double vy = i ? 7502.0 : 7500.0;
            astro::Realization sample;
            // The relative Y coordinate is 2t - 1 m. The crossing is between output knots.
            sample.state = {{7e6 + dx, i ? -4.0 * vy - 1.0 : -vy, 0}, {0, vy, 0}};
            sample.vehicle.mass_kg = 2.0 + 0.1 * std::tanh(draw.normal[1]);
            sample.forces = model;
            sample.attitude = [](astroforces::core::Epoch, const CartesianState&) {
                return std::array<double, 9>{0, 0, 1, 1, 0, 0, 0, 1, 0};
            };
            return sample;
        };
    }
    return plan;
}

/// @brief Compare every endpoint with the independent constant-acceleration solution.
/// @param plan Recoil plan at the selected solver settings.
/// @param draw Known state and vehicle perturbations.
void check_knots(const astro::Plan& plan, const mc::Draw& draw) {
    const auto ledger = astro::make_source(plan)(draw);
    require(ledger && std::ranges::equal(ledger->edges(), plan.epochs), "altered grid");
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& track = ledger->tracks()[i];
        require(track.id == i + 1 && track.bounds_provenance == plan.objects[i].bounds_provenance,
                "changed source identity");
        const double mass = 2.0 + 0.1 * std::tanh(draw.normal[1]);
        const double acceleration = (i ? 80.0 : 120.0) / (299'792'458.0 * mass);
        for (const auto& arc : track.arcs) {
            require(arc.status == trajectory::Status::available && arc.error &&
                        arc.error->derivative_m,
                    "incomplete path or missing bounds");
            for (std::size_t k = 0; k < 2; ++k) {
                const auto t = k ? arc.state.end : arc.state.begin;
                const double dt = (t.tai_ns - center.tai_ns) * 1e-9;
                const double elapsed = dt + (i ? 4 : 1);
                const auto& [r, v] = arc.state.samples[k];
                const double dx = i ? 1.0 + 0.25 * std::tanh(draw.normal[0]) : 0.0;
                require(std::abs(r[0] - (7e6 + dx)) < 1e-8 &&
                            std::abs(r[1] - (i ? dt * 7502.0 - 1.0 : dt * 7500.0)) < 1e-8 &&
                            std::abs(r[2] - 0.5 * acceleration * elapsed * elapsed) < 1e-15 &&
                            std::abs(v[2] - acceleration * elapsed) < 1e-15,
                        "recoil mismatch");
            }
        }
    }
}

/// @brief Unavailable time, invalid forces, insufficient work or bad metadata invalidate a draw.
/// @param draw Known realization for each rejection case.
void check_failures(const mc::Draw& draw) {
    const auto rejects = [&](auto change) {
        auto plan = crossing();
        change(plan);
        const auto result = astro::make_source(std::move(plan))(draw);
        require(!result && result.error() == mc::Error::source_failure, "accepted invalid path");
    };
    rejects([](auto& p) { p.solver.max_steps = 1; });
    rejects([](auto& p) { p.max_spacing = 1s; });
    rejects([](auto& p) { p.epochs[1] = p.epochs.front(); });
    rejects([](auto& p) { p.objects[0].bounds_provenance = {}; });
    rejects([](auto& p) { p.objects[0].bounds.derivative_m.reset(); });
    rejects([](auto& p) { p.objects[0].frame = ReferenceFrame::eme2000; });
    rejects([](auto& p) { p.utc = [](Instant, double) { return std::nullopt; }; });
    rejects([](auto& p) {
        auto& sample = p.objects[0].sample;
        sample = [sample](const mc::Draw& d) {
            auto result = sample(d);
            result.attitude = [](auto, auto) {
                return std::array<double, 9>{1, 0, 0, 0, 1, 0, 0, 0, -1}; // Reflection.
            };
            return result;
        };
    });
    for (auto forces : {recoil(-1), std::shared_ptr<const astroforces::Model>{}}) {
        rejects([&](auto& p) {
            auto& sample = p.objects[1].sample;
            sample = [sample, forces](const mc::Draw& d) {
                auto result = sample(d);
                result.forces = forces;
                return result;
            };
        });
    }
}
} // namespace

/// @brief Run the same ensemble on successively tighter integration and interpolation grids.
/// @return Zero if every sample and contact decision matches the analytic solution.
int main() try {
    auto plan = crossing();
    const std::array<double, 2> normal{1, -1};
    check_knots(plan, {0, normal});
    check_failures({0, normal});
    const mc::Plan ensemble{.trials = 64, .seed = 42, .modes = 2, .combined = {1.0}, .iid = true};
    const auto source = astro::make_source(plan);
    std::vector<std::expected<bool, mc::Error>> expected;
    const auto baseline = [&](const mc::Draw& draw) {
        // At the crossing, recoil along Z is under 1 micrometer. Check each radial
        // margin before using the sign of the first mode as an independent decision.
        require(std::abs(0.25 * std::tanh(draw.normal[0])) > 1e-5, "ambiguous analytic case");
        expected.emplace_back(draw.normal[0] < 0);
        return source(draw);
    };
    plan.epochs = {at(-2), at(-1), center, at(1), at(2)};
    plan.max_spacing = 1s;
    plan.solver.rtol *= 0.01;
    plan.solver.atol *= 0.01;
    plan.solver.max_step_s *= 0.5;
    check_knots(plan, {0, normal});
    const auto paired = mc::refine(ensemble, baseline, astro::make_source(plan));
    require(paired && paired->changed == 0 && paired->delta == 0. && paired->disagreement &&
                paired->refined.hits > 0 && paired->refined.hits < ensemble.trials &&
                paired->baseline.outcomes == expected && paired->refined.outcomes == expected,
            "Monte Carlo convergence check failed");
    std::cout << paired->refined.hits << "/" << ensemble.trials << " contacts on both grids, "
              << *paired->changed << " changed, 95% upper limit on disagreement "
              << paired->disagreement->marginal.upper << '\n';
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
