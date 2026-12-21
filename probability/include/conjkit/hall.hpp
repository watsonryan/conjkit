/**
 * @file hall.hpp
 * @brief Hall expected entries for two uncertain elliptic orbits at a common epoch.
 * @author Watson
 */
#pragma once

#include <conjkit/rates.hpp>
#include <conjkit/pc.hpp>

#include <array>
#include <cstddef>
#include <expected>
#include <optional>
#include <string_view>
#include <vector>

/// @brief Nonlinear encounter geometry, analytical time reduction and time-resolved sphere flux.
namespace conjkit::hall {

/// @brief State covariance with rows and columns in Cartesian position then velocity order.
using conjkit::Matrix6;

/// @brief SI states and joint covariance in one inertial frame near closest approach.
struct Encounter {
    CartesianState primary{};        ///< First object at the common epoch.
    CartesianState secondary{};      ///< Second object at the common epoch.
    Matrix6 primary_covariance{};    ///< First object's state covariance in SI units.
    Matrix6 secondary_covariance{};  ///< Second object's state covariance in SI units.
    Matrix6 cross_covariance{};      ///< Cross block with primary rows and secondary columns.
    double radius_m{};               ///< Combined hard-body radius in meters.
    double mu_m3_s2{3.986004418e14}; ///< Positive central gravitational parameter.
};

/// @brief Method that supplied the estimate.
enum class Method {
    reduced,       ///< Unit-sphere cubature agreeing with refined angular integration.
    reduced_full,  ///< Refined angular integration of the analytical time reduction.
    reduced_plane, ///< Effective conjunction plane when expressly requested.
    integrated,    ///< Numerical time integral over an automatic or explicit window.
    extended       ///< Numerical integral across the encounter segment.
};

/// @brief Failure to obtain an admissible and converged estimate.
enum class Error {
    invalid_input,  ///< Invalid controls, nonfinite state, radius or gravitational parameter.
    orbit,          ///< Degenerate or unbound orbit, or failed Kepler solution.
    covariance,     ///< Inconsistent joint covariance or singular position covariance.
    overlap,        ///< Peak overlap iteration failed.
    curvature,      ///< No isolated peak or nonpositive time curvature.
    angular,        ///< Surface integration failed to converge.
    time,           ///< Time refinement failed to converge.
    work_limit,     ///< The specified work budget was exhausted.
    numerical_range ///< Numerical range or resolution exceeded.
};

/// @brief Name a hall failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_input:
        return "invalid_input";
    case Error::orbit:
        return "orbit";
    case Error::covariance:
        return "covariance";
    case Error::overlap:
        return "overlap";
    case Error::curvature:
        return "curvature";
    case Error::angular:
        return "angular";
    case Error::time:
        return "time";
    case Error::work_limit:
        return "work_limit";
    case Error::numerical_range:
        return "numerical_range";
    }
    return "unknown";
}

/// @brief Controls for single-encounter calculations.
struct Options {
    std::optional<rates::Window> window{}; ///< Explicit integration limits in 3D only.
    bool full_window{};                    ///< Integrate the full encounter segment in 3D.
    rates::Probability probability{rates::Probability::count_only}; ///< Explicit entry model.
    rates::Surface surface{1e-6, 1e-30, 128}; ///< Angular refinement controls.
    double relative_tolerance{1e-6};          ///< Relative change required in 3D.
    double absolute_tolerance{1e-30};         ///< Absolute change allowance in 3D.
    unsigned max_refinements{12};             ///< Maximum time mesh subdivisions.
    unsigned max_iterations{64};              ///< Maximum overlap iterations per epoch.
    std::size_t max_samples{8193};            ///< Maximum time samples for integration.
    bool use_plane{};                         ///< Explicitly select the alternative plane in 2D.
    rates::Conditioning conditioning{
        rates::Conditioning::cara}; ///< CARA position floors or strict checks.
};

/// @brief Plane applicability and small-radius correction using the local density peak.
struct Assessment {
    double extended{};   ///< Duration divided by the shorter period, clipped to one.
    double offset{};     ///< Maximum absolute time divided by the shorter period, clipped to one.
    double inaccurate{}; ///< Fractional effect of the correction relative to the larger estimate.
    double log_correction{};       ///< Natural log correction from rectilinear to curved motion.
    std::optional<double> upper{}; ///< Diagnostic proxy. It provides no upper bound on probability.
    double peak_time_s{};          ///< Epoch offset of peak density.
    double sigma_time_s{};         ///< Local time scale from density curvature.
    rates::Window window{};        ///< Union of rectilinear and curved density intervals.
    rates::Remediation remediation{}; ///< Covariance and directional limit decisions.
};

/// @brief Local relative distribution at the iterated point of peak overlap.
struct Overlap {
    rates::Gaussian state{}; ///< Effective Cartesian Gaussian, secondary minus primary.
    unsigned iterations{};   ///< Linearizations evaluated.
    double mahalanobis2{};   ///< Squared position distance from the origin in whitened coordinates.
    rates::Remediation remediation{}; ///< Covariance and directional limit decisions.
};

/// @brief Completed estimate, alternatives and convergence evidence.
struct Result {
    rates::Evidence evidence{}; ///< Raw expected entries, capped estimate and optional model Pc.
    Method method{};            ///< Adopted method.
    double peak_time_s{};       ///< Density peak in 2D or largest sampled rate in 3D.
    double mean_time_s{};       ///< Rate-weighted time relative to the supplied epoch.
    double sigma_time_s{};      ///< Standard deviation of entry times.
    rates::Window window{};     ///< Estimated interval in 2D or actual integration window in 3D.
    double extended{};          ///< Duration relative to orbital period or segment duration.
    double offset{};            ///< Fractional time offset relative to period or segment limits.
    double inaccurate{};        ///< Alternative discrepancy in 2D or angular concentration in 3D.
    std::optional<double> plane_alternative{}; ///< Effective-plane disk mass if available.
    std::optional<double> lebedev{};     ///< Independent unit-sphere cubature in 2D if available.
    std::optional<double> refined{};     ///< Refined angular integral in 2D when converged.
    std::vector<rates::Point> samples{}; ///< Ordered rate samples in 3D.
    std::vector<rates::Peak> peaks{};    ///< Positive local maxima with time brackets in 3D.
    double effective_fraction{};         ///< Rate-weighted effective fraction of solid angle in 3D.
    double refinement_delta{};           ///< 2D angular change or 3D sum of panel changes / 15.
    unsigned refinements{};              ///< Time refinements in 3D or final angular order in 2D.
    std::size_t nodes{};                 ///< Angular nodes evaluated.
    unsigned overlap_iterations{};       ///< Largest number of iterations needed at any sample.
    rates::Window segment{};             ///< Dynamical limits of the encounter segment in 3D.
    rates::Remediation remediation{};    ///< Covariance and directional limit decisions.
    std::optional<pc::CovarianceAudit>
        plane_covariance{}; ///< Projected covariance used for the plane alternative.
};

/// @brief Propagate and linearize around the most probable coincident positions.
/// @param encounter Common-epoch pair.
/// @param time_s Signed offset in SI seconds.
/// @param max_iterations Maximum linearizations.
/// @param conditioning CARA overlap and position floors or strict covariance checks.
/// @return Relative Gaussian and iteration evidence or a failure.
[[nodiscard]] std::expected<Overlap, Error>
overlap(const Encounter& encounter, double time_s, unsigned max_iterations = 64,
        rates::Conditioning conditioning = rates::Conditioning::cara) noexcept;

/// @brief Evaluate plane applicability without a surface integration.
/// @param encounter Common-epoch pair.
/// @param conditioning CARA overlap and position floors or strict covariance checks.
/// @return Timing, plane correction and applicability or a failure.
[[nodiscard]] std::expected<Assessment, Error>
assess(const Encounter& encounter,
       rates::Conditioning conditioning = rates::Conditioning::cara) noexcept;

/// @brief Integrate a quadratic expansion of the negative log-density in time.
/// @param encounter Common-epoch pair.
/// @param options Angular controls and entry model.
/// @return Reduced count with alternatives and diagnostics or a failure.
[[nodiscard]] std::expected<Result, Error> two_dimensional(const Encounter& encounter,
                                                           Options options = {});

/// @brief Requested search and attempted integration domains, including failed calculations.
struct IntegrationWork {
    std::optional<rates::Window> domain{}; ///< Requested offsets or default dynamical segment.
    std::optional<rates::Window> window{}; ///< Attempted integration limits after survey.
    rates::Work work{}; ///< Rate quadrature cost and diagnostics, excluding the orbital survey.
    rates::Remediation remediation{}; ///< Covariance and directional limit decisions.
};
/// @brief Retain the actual work of an inward sphere flux integration even on failure.
/// @param encounter Common-epoch pair.
/// @param options Window, integration controls and entry model.
/// @param[out] work Replaced with this call's attempted limits and quadrature accounting.
/// @return Identical numerical result or failure to three_dimensional.
[[nodiscard]] std::expected<Result, Error>
three_dimensional_observed(const Encounter& encounter, Options options, IntegrationWork& work);

/// @brief Integrate inward sphere flux on two evolving orbital distributions.
/// @param encounter Common-epoch pair.
/// @param options Window, integration controls and entry model.
/// @return Count, rate history and convergence diagnostics or a failure.
[[nodiscard]] std::expected<Result, Error> three_dimensional(const Encounter& encounter,
                                                             Options options = {});

} // namespace conjkit::hall
