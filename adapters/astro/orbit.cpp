/**
 * @file orbit.cpp
 * @brief Check Astroforces degree-two gravity and Astrointegrator against exact equatorial circles.
 * @author Watson
 */
#include <conjkit/astro.hpp>

#include <astroforces/core/constants.hpp>
#include <astroforces/forces/gravity/gravity_sph_perturbation.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <utility>
#include <string>
#include <system_error>

namespace {
using namespace std::chrono_literals;
using namespace conjkit;
namespace af = astroforces::forces;
namespace constants = astroforces::core::constants;
namespace fs = std::filesystem;
namespace mc = trajectory_mc;

/// @brief TAI instant of 2020-01-01 00:00:00 UTC, midway through the test window.
constexpr Instant origin{1'577'836'837'000'000'000};

/// @brief Supply synthetic orientation and gravity files to the Astroforces file readers.
/// @details An aligned rotation axis leaves a zonal field invariant under Earth rotation.
/// The temporary directory is private to this run and contains no external data.
/// @return A model containing the monopole and fully normalized degree-two zonal term.
std::shared_ptr<const astroforces::Model> gravity() {
    const auto path = fs::temp_directory_path() /
                      ("conjkit-j2-" +
                       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    if (!fs::create_directory(path)) throw std::runtime_error("Cannot create gravity fixture");
    struct Cleanup {
        fs::path dir; ///< Newly created directory containing only the synthetic model.
        /// @brief Remove the three input files after Astroforces loads them.
        ~Cleanup() {
            std::error_code error;
            fs::remove_all(dir, error);
        }
    } cleanup{path};

    using Model = af::GravitySphAccelerationModel;
    const Model::Config config{.gravity_model_file = path / "earth.gfc",
                               .eop_finals_file = path / "finals",
                               .cip_xys_file = path / "xys",
                               .max_degree = 2,
                               .use_central = true,
                               .use_sph = true,
                               .use_solid_earth_tides = false,
                               .use_sun_tide = false,
                               .use_moon_tide = false,
                               .use_solid_earth_tide2 = false,
                               .mu_earth_m3_s2 = constants::kEarthMuM3S2,
                               .earth_equatorial_radius_m = constants::kEarthEquatorialRadiusM};
    std::ofstream(config.gravity_model_file)
        << std::setprecision(17)
        << "product_type gravity_field\nnorm fully_normalized\nerrors no\nmax_degree 2\n"
        << "earth_gravity_constant " << constants::kEarthMuM3S2 << '\n'
        << "radius " << constants::kEarthEquatorialRadiusM << '\n'
        << "tide_system tide_free\nend_of_head\ngfc 0 0 1 0\ngfc 2 0 "
        << -constants::kEarthJ2 / std::sqrt(5.) << " 0\ngfc 2 1 0 0\ngfc 2 2 0 0\n";
    std::ofstream(config.cip_xys_file) << "58848 0 0 0\n58849 0 0 0\n58850 0 0 0\n";
    // Include all 14 IERS fields, including the UT1 and LOD uncertainties.
    constexpr char orientation[] =
        " I 0.000000 0.000000 0.000000 0.000000 I 0.0000000 0.0000000 0.0000 0.0000\n";
    std::ofstream(config.eop_finals_file)
        << "19 12 31 58848.00" << orientation << "20  1  1 58849.00" << orientation
        << "20  1  2 58850.00" << orientation;

    astroforces::Config forces;
    auto gravity = Model::Create(config);
    if (!gravity) throw std::runtime_error("Cannot load the synthetic gravity field");
    forces.add("gravity", std::make_unique<af::GravitySphPerturbationModel>(std::move(gravity)));
    auto model = astroforces::Model::load(std::move(forces));
    if (!model) throw std::runtime_error(model.error().message);
    return std::make_shared<const astroforces::Model>(std::move(*model));
}

/// @brief Evaluate a circular solution without an integrator or a force evaluation.
/// @details On the equator the potential is mu/r times (1 + J2 (R/r)^2 / 2).
/// Differentiation gives the radial acceleration that fixes the circular speed.
/// @param secondary Select the retrograde path when true.
/// @param trial The two cases have radial separations of 4 m and 6 m.
/// @param epoch Requested instant in TAI.
/// @return GCRF position in meters and velocity in meters per second.
CartesianState circle(bool secondary, std::uint64_t trial, Instant epoch) {
    const double gap = trial == 0 ? 4. : 6.;
    const double r = 7'000'000. + (secondary ? gap : 0.);
    const double ratio = constants::kEarthEquatorialRadiusM / r;
    const double correction = 1. + 1.5 * constants::kEarthJ2 * ratio * ratio;
    const double speed =
        std::sqrt(constants::kEarthMuM3S2 * correction / r) * (secondary ? -1. : 1.);
    const double angle = (speed / r) * ((epoch.tai_ns - origin.tai_ns) * 1e-9 - 5.);
    const double c = std::cos(angle), s = std::sin(angle);
    return {{r * c, r * s, 0.}, {-speed * s, speed * c, 0.}};
}

/// @brief Propagate one object forward and the other backward over the same 5,800 seconds.
/// @return A public adapter plan for two counterrotating equatorial orbits.
astro::Plan orbits() {
    astro::Plan plan;
    for (int t = -2900; t <= 2900; t += 10)
        plan.epochs.push_back({origin.tai_ns + t * 1'000'000'000LL});
    plan.max_spacing = 10s;
    plan.solver = {.rtol = 1e-12, .atol = 1e-12, .max_step_s = 10., .max_steps = 10000};
    plan.utc = [](Instant start, double seconds) {
        // The UTC offset from TAI is constant over this test window.
        return astroforces::core::Epoch{1'577'836'800. + (start.tai_ns - origin.tai_ns) * 1e-9 +
                                        seconds};
    };
    const auto forces = gravity();
    for (std::size_t i = 0; i < 2; ++i) {
        auto& object = plan.objects[i];
        object.id = i + 1;
        object.revision = 1;
        object.name = i ? "retrograde" : "prograde";
        object.frame = ReferenceFrame::gcrf;
        object.epoch = i ? plan.epochs.back() : plan.epochs.front();
        // For 10 s arcs, r*(omega*h)^4 < 0.096 m. The Hermite position remainder
        // is bounded by this value / 384. Allow 10 micrometers for endpoint positions.
        // A cubic Taylor expansion bounds the normalized derivative error by
        // (1/6 + 1.5/24 + 1/6) times the same fourth derivative bound.
        object.bounds = {0.0003, 0.05};
        object.bounds_provenance =
            digest::sha256("equatorial J2 circle, 10 s cubic Hermite bounds");
        object.sample = [i, epoch = object.epoch, forces](const mc::Draw& draw) {
            astro::Realization result;
            result.state = circle(i != 0, draw.index, epoch);
            result.vehicle.mass_kg = 500.;
            result.forces = forces;
            result.attitude = [](auto, const auto&) {
                return std::array<double, 9>{1, 0, 0, 0, 1, 0, 0, 0, 1};
            };
            return result;
        };
    }
    return plan;
}

/// @brief Measure the Euclidean error between two vectors in the same units.
/// @param a Integrated position or velocity.
/// @param b Closed-form reference.
/// @return Norm of their difference.
double distance(const Vec3& a, const Vec3& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}
} // namespace

/// @brief Verify both complete trajectories and the contact decisions between samples.
/// @details The circles align at t = 5 s. The radial separation is a lower bound on
/// distance everywhere and is attained at alignment. Only the first pair meets within 5 m.
/// @return Zero on success, or one on a source, integration or screening error.
int main() try {
    const auto plan = orbits();
    const auto source = astro::make_source(plan);
    double position = 0., velocity = 0.;
    const auto result = mc::run({.trials = 2, .combined = {5.}}, [&](const mc::Draw& draw) {
        auto ledger = source(draw);
        if (!ledger || !std::ranges::equal(ledger->edges(), plan.epochs))
            throw std::runtime_error("Incomplete gravity propagation");
        for (std::size_t i = 0; i < 2; ++i) {
            for (const auto& arc : ledger->tracks()[i].arcs) {
                for (std::size_t j = 0; j < 2; ++j) {
                    const auto epoch = j ? arc.state.end : arc.state.begin;
                    const auto exact = circle(i != 0, draw.index, epoch);
                    const auto& state = arc.state.samples[j];
                    position = std::max(position, distance(state.position_m, exact.position_m));
                    velocity = std::max(velocity, distance(state.velocity_mps, exact.velocity_mps));
                }
            }
        }
        return ledger;
    });
    std::cout << "Maximum J2 knot errors " << position << " m, " << velocity << " m/s\n";
    if (!(position < 1e-5 && velocity < 2e-8))
        throw std::runtime_error("Integrated orbit differs from the J2 circle");
    if (!result || result->reason || result->outcomes.size() != 2 || result->outcomes[0] != true ||
        result->outcomes[1] != false)
        throw std::runtime_error("Incorrect contact decision between samples");
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
