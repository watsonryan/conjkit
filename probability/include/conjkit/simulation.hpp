/**
 * @file simulation.hpp
 * @brief Propagate paired Monte Carlo draws from their common epoch under perturbations.
 * @author Watson
 */
#pragma once
#include <conjkit/sdmc.hpp>

/// @brief Ground studies using numerical force integration for every joint state draw.
namespace conjkit::simulation {
/// @brief Primary and secondary inertial states at a common epoch.
using Pair = orbital_sampling::Pair;
/// @brief Finite observation interval with central gravitational parameter and radius.
using Window = orbital_sampling::Window;
/// @brief Invalid model, numerical range, convergence and work errors.
using Error = orbital_sampling::Error;
/// @brief Original cause and the first failed global sample, if applicable.
using Failure = sdmc::Failure;
/// @brief Geometry and timing of one propagated trial.
using Trial = sdmc::Trial;
/// @brief Complete fixed-size study with limits and contact statistics.
using Estimate = sdmc::Estimate;
/// @brief Solar distance used for the reference radiation acceleration in meters.
inline constexpr double astronomical_unit_m = 149597870700.;

/// @brief Scalar properties of one spacecraft.
struct Spacecraft {
    double drag_area_m2_kg{}; ///< Drag coefficient times effective area per unit mass.
    double radiation_mps2{};  ///< Outward acceleration under full illumination at one AU.
    /// @brief Compare force coefficients.
    /// @param other Second set of coefficients.
    /// @return True if both parameters agree.
    bool operator==(const Spacecraft& other) const noexcept = default;
};

/// @brief Exponential atmosphere co-rotating about the inertial Z axis.
struct Atmosphere {
    double density_kg_m3{};             ///< Reference density. Zero disables atmospheric drag.
    double reference_height_m{400000.}; ///< Reference radial height above the reference sphere.
    double scale_height_m{60000.};      ///< Positive scale height in meters.
    double rotation_rad_s{7.292115e-5}; ///< Signed spin rate.
    /// @brief Compare all atmospheric parameters.
    /// @param other Second atmosphere.
    /// @return True if the environmental models agree.
    bool operator==(const Atmosphere& other) const noexcept = default;
};

/// @brief A third body's differential point-mass gravity.
struct Body {
    double mu_m3_s2{};       ///< Gravitational parameter, zero to disable this source.
    Vec3 position_m{};       ///< Position relative to the central body at the input epoch.
    Vec3 velocity_mps{};     ///< Velocity relative to the central body at the input epoch.
    double orbit_mu_m3_s2{}; ///< Positive for elliptic motion or zero for constant velocity.
    /// @brief Compare third-body configurations.
    /// @param other Second source.
    /// @return True for the same force and motion.
    bool operator==(const Body& other) const noexcept = default;
};

/// @brief Force model in a centered inertial frame aligned to the body's symmetry axis.
struct Model {
    double reference_radius_m{
        6378137.};            ///< Equatorial radius for harmonics and atmospheric height.
    double j2{1.08262668e-3}; ///< Unnormalized second zonal coefficient.
    double j3{};              ///< Unnormalized third zonal coefficient.
    double j4{};              ///< Unnormalized fourth zonal coefficient.
    Atmosphere atmosphere{};  ///< Exponential co-rotating atmosphere.
    std::array<Spacecraft, 2> spacecraft{}; ///< Separate primary and secondary coefficients.
    std::array<Body, 2> bodies{};           ///< Optional differential point-mass sources.
    Vec3 sun_m{};            ///< Geocentric sun position at the epoch for radiation pressure.
    Vec3 sun_velocity_mps{}; ///< Constant geocentric solar velocity over the interval.
    /// @brief Compare every input used in the force calculation.
    /// @param other Second model.
    /// @return True if the model parameters agree.
    bool operator==(const Model& other) const noexcept = default;
};

/// @brief Local step-doubling and dense interpolation tolerances.
struct Integrator {
    double maximum_step_s{20.};          ///< Largest allowed integration step in seconds.
    double position_tolerance_m{1e-6};   ///< Positive local position error scale per component.
    double velocity_tolerance_mps{1e-9}; ///< Positive local velocity error scale per component.
    double relative_tolerance{1e-14};    ///< Nonnegative additional relative error scale.
    std::uint32_t max_steps{100000};     ///< Maximum attempted steps per draw, including the coast.
    /// @brief Compare integration controls.
    /// @param other Second set of controls.
    /// @return True for identical numerical settings.
    bool operator==(const Integrator& other) const noexcept = default;
};

/// @brief Complete propagation from elapsed time zero to a requested offset.
struct Propagation {
    Pair state;               ///< Final inertial Cartesian states.
    std::uint32_t accepted{}; ///< Accepted steps.
    std::uint32_t rejected{}; ///< Rejected steps.
};

/// @brief Frozen brute-force study. The ensemble epoch may precede the observation interval.
struct Study {
    orbital_sampling::Study ensemble; ///< Full 12-state Gaussian and predeclared observation plan.
    Model model{};                    ///< Physical model used identically by every worker.
    Integrator integrator{};          ///< Numerical controls.
    sdmc::Options options{};          ///< Timing resolution, contact bins and reporting target.
};
/// @brief Counts over a consecutive range of global trial numbers.
using Shard = sdmc::Partition<Study>;

/// @brief Evaluate the specified physical model for one spacecraft.
/// @param state Cartesian state in the common frame at the requested time.
/// @param mu_m3_s2 Primary gravitational parameter.
/// @param elapsed_s Time in seconds since the common input epoch.
/// @param model Physical parameters.
/// @param object Zero for primary or one for secondary.
/// @return Acceleration in m/s² or a parameter or numerical error.
[[nodiscard]] std::expected<Vec3, Error> acceleration(const CartesianState& state, double mu_m3_s2,
                                                      double elapsed_s, const Model& model,
                                                      unsigned object) noexcept;

/// @brief Propagate both objects with adaptive numerical integration.
/// @param initial Pair of states at time zero.
/// @param mu_m3_s2 Primary gravitational parameter.
/// @param elapsed_s Signed duration from the ensemble epoch.
/// @param model Physical parameters.
/// @param integrator Error tolerances and work limit.
/// @return Propagated states and work counts or a typed failure.
[[nodiscard]] std::expected<Propagation, Error> propagate(const Pair& initial, double mu_m3_s2,
                                                          double elapsed_s, const Model& model = {},
                                                          Integrator integrator = {}) noexcept;

/// @brief Coast to the observation start and scan continuous interpolants over the closed window.
/// @param initial Cartesian states at the ensemble epoch.
/// @param window Search times, central gravitational parameter and physical threshold.
/// @param model Physical parameters.
/// @param integrator Local numerical controls.
/// @param options Timing and reporting controls.
/// @return Closest states, contact diagnostics and work counts or a typed error.
[[nodiscard]] std::expected<Trial, Error> evaluate(const Pair& initial, const Window& window,
                                                   const Model& model = {},
                                                   Integrator integrator = {},
                                                   sdmc::Options options = {}) noexcept;

/// @brief Reproduce one trial with its sampled input and contact diagnostics.
/// @param study Frozen study.
/// @param index Global trial number.
/// @return Trial or a typed failure.
[[nodiscard]] std::expected<Trial, Error> trial(const Study& study, std::uint64_t index) noexcept;

/// @brief Execute one range independently of all other workers.
/// @param study Frozen study.
/// @param first Global starting index.
/// @param count Number of trials up to sampling::max_shard_trials.
/// @return Complete shard or a failure with the affected trial number.
[[nodiscard]] std::expected<Shard, Failure> sample(const Study& study, std::uint64_t first,
                                                   std::uint64_t count) noexcept;

/// @brief Validate and reduce sorted worker outputs.
/// @param study Expected plan.
/// @param shards Complete ordered partition.
/// @return Fixed-size binomial estimate or a typed error.
[[nodiscard]] std::expected<Estimate, Failure> aggregate(const Study& study,
                                                         std::span<const Shard> shards) noexcept;

/// @brief Execute all declared numerical trials on this worker.
/// @param study Frozen model and fixed sample size.
/// @return Complete estimate or the first failure.
[[nodiscard]] std::expected<Estimate, Failure> run(const Study& study) noexcept;
} // namespace conjkit::simulation
