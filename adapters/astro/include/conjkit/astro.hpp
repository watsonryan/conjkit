/**
 * @file astro.hpp
 * @brief Generate paired Monte Carlo paths with Astroforces and Astrointegrator.
 * @author Watson
 */
#pragma once

#include <conjkit/trajectory_mc.hpp>
#include <astroforces/forces/core/perturbation.hpp>

#include <array>
#include <chrono>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

/// @brief Optional producer of sampled Cartesian trajectories for continuous contact screening.
namespace conjkit::astro {
/// @brief Row-major rotation from the selected inertial frame into spacecraft body axes.
using Attitude =
    std::function<std::array<double, 9>(astroforces::core::Epoch, const CartesianState&)>;

/// @brief One realization at the object's orbit determination epoch.
struct Realization {
    CartesianState state{}; ///< Cartesian position and velocity in the object's inertial frame.
    astroforces::sc::SpacecraftProperties vehicle{}; ///< Sampled mass, coefficients and geometry.
    std::shared_ptr<const astroforces::forces::PerturbationStack>
        forces;        ///< All acceleration terms.
    Attitude attitude; ///< Required orientation at each force evaluation.
};

/// @brief Fixed object metadata and a sampler that can share factors between both objects.
struct Object {
    std::uint64_t id{};       ///< Unique positive object identifier.
    std::uint64_t revision{}; ///< Positive version of the input solution.
    std::string name;         ///< Unique identifier in the native trajectory product.
    ReferenceFrame frame{ReferenceFrame::itrf}; ///< Must select GCRF or EME2000 explicitly.
    Instant epoch{};       ///< TAI epoch of the sampled state, independent of the output grid.
    MotionBounds bounds{}; ///< Uniform position and normalized derivative error for each cubic.
    digest::Hash bounds_provenance{}; ///< Identity of the evidence for these bounds.
    std::function<Realization(const trajectory_mc::Draw&)> sample; ///< Called once per draw.
};

/// @brief Adaptive RKF78 controls for positions in meters, velocities in m/s and time in seconds.
struct Solver {
    double rtol{};       ///< Positive relative tolerance.
    double atol{};       ///< Positive scalar absolute tolerance in each state component's units.
    double max_step_s{}; ///< Maximum integration step, independent of the requested output spacing.
    int max_steps{};     ///< Budget of attempted steps per object and draw in both directions.
};

/// @brief Map a TAI reference and a signed SI offset to UTC Unix seconds, or reject the epoch.
using Utc = std::function<std::optional<astroforces::core::Epoch>(Instant, double)>;

/// @brief Propagation and normalization contract shared by every realization.
struct Plan {
    std::array<Object, 2> objects; ///< Primary and secondary, in the same inertial frame.
    std::vector<Instant> epochs;   ///< Strictly increasing TAI output epochs, including both ends.
    std::chrono::nanoseconds max_spacing{}; ///< Maximum allowed gap between successive outputs.
    Solver solver{};                        ///< Internal integration controls.
    Utc utc;                                ///< Required time mapping for every force stage.
};

/// @brief Bind the plan by value for use with trajectory_mc::run.
/// @param plan Ordered object samplers, time conversion, output grid and solver controls.
/// @return A source reporting source_failure on invalid inputs, failed steps or incomplete paths.
[[nodiscard]] trajectory_mc::Source make_source(Plan plan);
} // namespace conjkit::astro
