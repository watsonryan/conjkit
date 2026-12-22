/**
 * @file credibility.hpp
 * @brief Gaussian credibility diagnostics for a plane, a sphere or a sampled history.
 * @author Watson
 */
#pragma once

#include <conjkit/plane.hpp>
#include <conjkit/rates.hpp>
#include <conjkit/radius.hpp>

#include <array>
#include <cstddef>
#include <expected>
#include <functional>
#include <span>
#include <string_view>
#include <vector>

/// @brief Ground diagnostics based on peak Gaussian possibility over collision geometry.
namespace conjkit::credibility {

/// @brief Reason the requested credibility study has no result.
enum class Error {
    invalid_input,   ///< Invalid model, nonfinite state, setting or timestamp.
    covariance,      ///< Invalid covariance or unsupported conditioning.
    numerical_range, ///< Arithmetic range loss or unrepresentable score.
    no_convergence,  ///< Numerical search exhausted its budget.
    no_direction,    ///< No admissible inward direction in the deterministic model.
    state_failure,   ///< State propagation failed at a required time.
    sample_limit     ///< Number of requested time samples exceeds the budget.
};

/// @brief Name a credibility failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_input:
        return "invalid_input";
    case Error::covariance:
        return "covariance";
    case Error::numerical_range:
        return "numerical_range";
    case Error::no_convergence:
        return "no_convergence";
    case Error::no_direction:
        return "no_direction";
    case Error::state_failure:
        return "state_failure";
    case Error::sample_limit:
        return "sample_limit";
    }
    return "unknown";
}

/// @brief Closest point to a Gaussian mean in the closed collision disk.
struct Planar {
    double uc;                       ///< Credibility score exp(-minimum_squared/2).
    double minimum_squared;          ///< Estimated minimum squared Mahalanobis distance.
    std::array<double, 2> nearest_m; ///< Optimizing disk point in the supplied axes, in meters.
    double radius_residual;          ///< Relative radial mismatch, zero for an interior optimum.
    unsigned iterations;             ///< Bisections used to solve the secular equation.
};

/// @brief Numerical budgets for each spherical search and the full history.
struct Options {
    double tolerance{1.e-8};       ///< Allowed gap in the squared-distance objective.
    std::size_t max_cells{65536};  ///< Spherical triangle evaluations per time sample.
    std::size_t max_samples{4096}; ///< Evaluation budget, including time refinements.
};

/// @brief Highest computed credibility on one collision sphere.
struct Spatial {
    double uc; ///< Credibility score, distinct from an integrated collision probability.
    double minimum_squared;  ///< Estimated minimum including the radial velocity penalty.
    Vec3 normal;             ///< Selected outward unit normal.
    double position_squared; ///< Positional contribution to the selected objective.
    double velocity_penalty; ///< Additional outward radial velocity penalty.
    double residual;         ///< Numerical difference from remaining lower estimates.
    std::size_t cells;       ///< Spherical cells examined.
};

/// @brief Distribution supplied at one offset from a common time origin.
struct Sample {
    double time_s;         ///< Elapsed seconds.
    rates::Gaussian state; ///< Relative Gaussian at that time.
};

/// @brief Peak and numerical diagnostics on an explicitly supplied time grid.
struct Series {
    std::vector<double> times_s;  ///< Requested time offsets in seconds.
    std::vector<Spatial> samples; ///< One spherical result per input time.
    std::size_t peak_index{};     ///< Index of the first maximum score on the grid.
    double max_uc{};              ///< Maximum credibility among the supplied times.
    double time_s{};              ///< Offset in seconds of the selected maximum.
    std::size_t cells{};          ///< Total number of spherical cells examined.
};

/**
 * @brief Minimize Mahalanobis distance on the closed disk and compute the 2D credibility.
 * @param plane Relative Gaussian mean and covariance in the encounter plane.
 * @param radius Positive combined radius in meters.
 * @param max_iterations Maximum secular equation bisections, one through 256.
 * @return Credibility and optimizer diagnostics or an explicit failure.
 */
[[nodiscard]] std::expected<Planar, Error> disk(pc::Plane plane, HardBodyRadius radius,
                                                unsigned max_iterations = 128) noexcept;

/**
 * @brief Minimize the effective squared distance on the sphere at one instant.
 * @param state Joint Gaussian of relative position and velocity in common inertial axes.
 * @param radius Positive combined radius in meters.
 * @param options Numerical search controls.
 * @return Credibility, selected normal and numerical diagnostics or a typed failure.
 */
[[nodiscard]] std::expected<Spatial, Error> sphere(rates::Gaussian state, HardBodyRadius radius,
                                                   Options options = {});

/**
 * @brief Evaluate all supplied distributions and return the first sampled maximum.
 * @param samples Strictly time-ordered Gaussian distributions.
 * @param radius Positive combined radius in meters.
 * @param options Numerical search controls and sample budget.
 * @return Full series or an explicit failure without a partial maximum.
 */
[[nodiscard]] std::expected<Series, Error> maximum(std::span<const Sample> samples,
                                                   HardBodyRadius radius, Options options = {});

/**
 * @brief Compute credibility at supplied offsets of a ballistic error model.
 * @param arc Epoch state error distribution and deterministic acceleration.
 * @param times_s Strictly increasing offsets in seconds.
 * @param radius Positive combined radius in meters.
 * @param options Numerical search controls and sample budget.
 * @return Full series or an explicit failure without a partial maximum.
 */
[[nodiscard]] std::expected<Series, Error> maximum(const rates::Arc& arc,
                                                   std::span<const double> times_s,
                                                   HardBodyRadius radius, Options options = {});

/// @brief Relative Gaussian for a supplied physical time offset in seconds.
using Path = std::function<std::expected<rates::Gaussian, Error>(double)>;
/// @brief Independent spatial and temporal tolerances for a time-varying encounter.
struct PeakOptions {
    Options spatial{}; ///< Spatial controls with max_samples applied to all evaluations.
    double time_tolerance_s{1.e-7}; ///< Positive final width for each refined bracket in seconds.
};
/// @brief Refined time maximum with original samples and explicit work counts.
struct Peak {
    Series grid{};             ///< Complete initial series, including the unrefined maximum.
    double time_s{};           ///< Time of the largest resolved score in seconds.
    Spatial sample{};          ///< Selected spatial result.
    std::size_t evaluations{}; ///< Total time samples, including the initial grid.
    std::size_t cells{};       ///< Total triangle evaluations including temporal refinement.
    bool boundary{};           ///< Selected time is the first or last supplied epoch.
};
/// @brief Refine every sampled local maximum on a nonlinear Gaussian trajectory.
/// @param path Provider of the relative state at each requested time, e.g. Hall peak overlap.
/// @param times_s Two or more increasing initial offsets in seconds, including both bounds.
/// @param radius Positive combined radius in meters.
/// @param options Spatial, temporal and work controls.
/// @return Initial series and refined peak, or the failing model or search stage.
[[nodiscard]] std::expected<Peak, Error> peak(const Path& path, std::span<const double> times_s,
                                              HardBodyRadius radius, PeakOptions options = {});
} // namespace conjkit::credibility
