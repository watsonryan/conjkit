/**
 * @file rates.hpp
 * @brief Gaussian inward sphere flux and expected counts for ground studies.
 * @author Watson
 */
#pragma once

#include <conjkit/geometry.hpp>
#include <conjkit/covariance_policy.hpp>
#include <conjkit/radius.hpp>

#include <array>
#include <cstddef>
#include <expected>
#include <functional>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

/// @brief Time-dependent Gaussian models of inward crossings of a hard-body sphere.
namespace conjkit::rates {

/// @brief Select strict covariance validation or the CARA convention for the requested method.
using Conditioning = pc::CovariancePolicy;

/// @brief Audit of position covariance conditioning and directional speed limits.
struct Remediation {
    std::size_t evaluations{}; ///< Position matrices examined, including repeated evaluations.
    std::size_t clipped{};     ///< Individual position eigenvalues raised to the floor.
    std::size_t nonpositive_directions{}; ///< Directional variances at or below zero.
    std::size_t negative_directions{};    ///< Strictly negative subset of nonpositive directions.
    double floor_m2{};                    ///< Applied position eigenvalue floor, in square meters.
    std::optional<double>
        minimum_eigenvalue_m2{}; ///< Smallest position eigenvalue before clipping.

    std::size_t precision_clipped{}; ///< Eigenvalues raised in standalone Hall overlap precision.
    double precision_floor_per_m2{}; ///< Standalone Hall precision floor in inverse square meters.

    /// @brief Combine work from separate intervals of the same assessment.
    /// @param other Diagnostics with the same combined hard-body radius.
    void merge(const Remediation& other) noexcept;
};

/// @brief Principal axes retained to evaluate highly anisotropic CARA position distributions.
struct PositionBasis {
    Covariance3 axes{}; ///< Unit eigenvectors by row in ascending order of variance.
    Vec3 variance_m2{}; ///< Floored position variances in square meters.
};

/// @brief Relative Cartesian state and covariance in common inertial axes.
struct Gaussian {
    CartesianState mean{};     ///< Secondary minus primary, in meters and meters per second.
    Covariance3 position_m2{}; ///< Original position block A, positive definite in strict mode.
    Covariance3 velocity_position_m2ps{}; ///< Cross block B with velocity rows.
    Covariance3 velocity_m2ps2{};         ///< Marginal velocity block C.
};

/// @brief Deterministic mean acceleration and ballistic propagation of the epoch errors.
struct Arc {
    Gaussian epoch{};         ///< Distribution at the time origin.
    Vec3 acceleration_mps2{}; ///< Constant relative acceleration in meters per second squared.
};

/// @brief Gaussian description with velocity dispersion supplied after conditioning.
struct Flow {
    CartesianState mean{};                ///< Mean position and velocity at the sampled time.
    Covariance3 position_m2{};            ///< Positive definite position block A.
    Covariance3 velocity_position_m2ps{}; ///< Velocity-position cross covariance B.
    Covariance3 residual_m2ps2{};         ///< Conditional velocity covariance C - B A^-1 B^T.
    std::optional<PositionBasis> cara{};  ///< Only for condition_orbital with CARA conventions.
};

/// @brief Explicit additional assumption for the probability of at least one inward entry.
enum class Probability {
    count_only,   ///< Supply expected entries and a model upper limit only.
    single_entry, ///< Caller asserts that at most one entry is possible.
    poisson       ///< Caller assumes an inhomogeneous Poisson process.
};

/// @brief Expected entries and a separately labeled probability when requested.
struct Evidence {
    double nc{};       ///< Raw integrated count, potentially greater than one.
    double pc_upper{}; ///< Model upper limit min(1,Nc), evaluated on the estimated count.
    Probability interpretation{}; ///< Caller-selected interpretation of the count.
    std::optional<double> pc;     ///< Absent for count only or a contradicted single-entry model.
};

/// @brief Polar and azimuthal quadrature controls.
struct Surface {
    double relative_tolerance{1e-7}; ///< Maximum relative change per refinement.
    double absolute_tolerance{
        1e-18};             ///< Absolute allowance, per second for rates or count for reduction.
    unsigned max_order{64}; ///< Power of two from 8 to 128. Convergence needs at least 16.
};

/// @brief Integration limits in seconds relative to a common epoch.
struct Window {
    double begin_s; ///< First time in seconds.
    double end_s;   ///< Last time in seconds.
};

/// @brief Time integration settings and total work budget for one call.
struct Options {
    static constexpr unsigned refinement_limit = 20; ///< Most time mesh halvings per integral.
    double max_step_s{};             ///< Required positive upper bound on the initial uniform step.
    double relative_tolerance{1e-6}; ///< Maximum relative change of the time integral.
    double absolute_tolerance{1e-15}; ///< Absolute change allowance for the time integral.
    Probability probability{Probability::count_only}; ///< Entry probability assumption.
    Surface surface{};                                ///< Per-sample integration settings.
    std::size_t max_nodes{20'000'000};                ///< Total sphere nodes including peak probes.
    std::size_t max_samples{8193};                    ///< Total time samples including peak probes.
    unsigned max_refinements{10}; ///< Maximum mesh halvings, from one through twenty.
    unsigned peak_iterations{8};  ///< Maximum bracket bisections per interior peak, at most 24.
};

/// @brief Reason an estimate is unavailable.
enum class Error {
    invalid_input,   ///< Nonfinite or nonpositive geometry, invalid settings or unordered window.
    covariance,      ///< Inconsistent or numerically singular covariance.
    numerical_range, ///< Unrepresentable intermediate, probability or time resolution.
    nonpositive_curvature, ///< The analytical time approximation has no finite width.
    surface_convergence,   ///< Angular refinement exhausted the order limit.
    time_convergence,      ///< Rate history did not converge within the available mesh halvings.
    work_limit             ///< Total node or time sample budget exhausted.
};

/// @brief Name a rate fault for a diagnostic or report.
/// @param error Fault returned by a rate or count calculation.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    constexpr std::array<std::string_view, 7> names{
        "invalid_input",       "covariance",       "numerical_range", "nonpositive_curvature",
        "surface_convergence", "time_convergence", "work_limit"};
    const auto index = static_cast<std::size_t>(error);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief Single-time inward sphere flux and angular diagnostics.
struct Rate {
    double per_s{};              ///< Expected inward entries per second.
    double refinement_delta{};   ///< Final absolute rate change.
    unsigned order{};            ///< Final polar order.
    std::size_t nodes{};         ///< Cumulative sphere nodes.
    bool underflow{};            ///< An unresolved remote contribution rounded to zero.
    double effective_fraction{}; ///< Fraction of solid angle effective in the flux integral.
};

/// @brief Analytic time reduction of the frozen inward speed and quadratic density exponent.
struct Approximation {
    Evidence evidence;       ///< Count over all real times under the approximation.
    double mean_time_s;      ///< Rate-weighted epoch offset in seconds.
    double sigma_time_s;     ///< Rate-weighted time dispersion in seconds.
    double refinement_delta; ///< Final absolute count change.
    unsigned order;          ///< Final polar order.
    std::size_t nodes;       ///< Cumulative sphere nodes.
};

/// @brief A row of the final time grid.
struct Point {
    double time_s; ///< Seconds relative to the common epoch.
    Rate rate;     ///< Sphere estimate at this time.
};

/// @brief Sampled local maximum and its numerical search bracket.
struct Peak {
    double time_s;  ///< Offset of highest observed rate in seconds.
    double per_s;   ///< Observed rate at this offset.
    double left_s;  ///< Left edge of numerical bracket.
    double right_s; ///< Right edge of numerical bracket.
    bool boundary;  ///< Grid maximum touches a time boundary.
};

/// @brief Explicit error information independent of convergence diagnostics.
struct CountBounds {
    double low{};  ///< Lower bound on expected inward entries.
    double high{}; ///< Upper bound on expected inward entries.
};
/// @brief Numerical evidence for a rate integral, never an overlap probability guarantee.
struct Quality {
    bool converged{};          ///< Numerical mesh criteria passed.
    bool underflow{};          ///< A sampled angular contribution underflowed.
    std::size_t evaluations{}; ///< All successful path evaluations including peak probes.
    double angular_delta{};    ///< Largest observed angular refinement difference, per second.
    std::optional<CountBounds> numerical{}; ///< Conditional count interval from supplied bounds.
    std::optional<double> omitted_upper{};  ///< Separate bound on excluded tails, if available.
    std::size_t nonpositive_directions{};   ///< CARA angular nodes using the nominal speed limit.
    std::size_t negative_directions{};      ///< Nodes with strictly negative radial variance.
};
/// @brief Completed integration over a finite time window.
struct History {
    Evidence evidence{};        ///< Expected entries and selected interpretation.
    std::vector<Point> samples; ///< Final uniform Simpson mesh in increasing time.
    std::vector<Peak> peaks;    ///< Positive local maxima in chronological order.
    double refinement_delta{};  ///< Absolute change of the last time refinement.
    unsigned refinements{};     ///< Mesh halvings performed.
    std::size_t nodes{};        ///< Total number of angular samples, including peak searches.
    std::size_t probes{};       ///< Additional time evaluations for peak searches.
    Quality quality{};          ///< Convergence, range, cost and independently justified bounds.
};

/// @brief External state provider accepting seconds from a common epoch.
using Path = std::function<std::expected<Flow, Error>(double)>;

/// @brief Independently established uniform bounds for a particular rate provider.
struct Variation {
    double slope_per_s2;     ///< Lipschitz constant for the true rate on this piece.
    double node_error_per_s; ///< Node error including quadrature and roundoff.
};
/// @brief One interval with its own one-sided values at known changes.
struct Piece {
    Window window;                        ///< Offsets relative to the common time origin.
    Path path;                            ///< Provider for both endpoint limits and the interior.
    std::optional<Variation> variation{}; ///< Absent when only an estimate is justified.
};
/// @brief Uniform upper bound on expected entries in one exactly identified support gap.
struct Omission {
    Window window; ///< Entire excluded interval relative to the provider origin.
    double upper;  ///< Independent nonnegative bound including endpoint conventions.
};
/// @brief Quadrature costs and refinement diagnostics retained even on failure.
struct Work {
    std::size_t samples{};  ///< Time samples attempted, including a failed provider call.
    std::size_t nodes{};    ///< Angular integrand evaluations, including incomplete rules.
    unsigned refinements{}; ///< Completed time mesh refinements.
    std::optional<double> angular_delta{}; ///< Largest last angular change per second, if observed.
    std::optional<double> time_delta{};    ///< Last count refinement indicator, if observed.
    bool underflow{};                      ///< At least one remote rate was unresolved.
};
/// @brief Result of a split calculation or an explicit coverage gap.
struct Cell {
    Window window;                    ///< Clipped physical interval, in seconds.
    std::optional<History> history{}; ///< Numerical evidence when available.
    std::optional<Error> error{};     ///< Cause of an attempted calculation failure.
    bool unsupported{};               ///< No provider covered this interval.
    Work work{}; ///< Actual cost and range diagnostics up to success or failure.
    std::optional<Variation> variation{};  ///< Supplied bounds, even if contradicted.
    std::optional<double> omitted_upper{}; ///< Independent entry bound on this gap only.
};
/// @brief Continuous-time coverage, retaining every unresolved interval.
struct Coverage {
    std::vector<Cell> cells{};              ///< Ordered disjoint interiors covering the request.
    std::optional<Evidence> total{};        ///< Present only when every piece succeeded.
    std::optional<CountBounds> numerical{}; ///< Conditional numerical bounds on a complete result.
    std::optional<CountBounds> supported_numerical{}; ///< Bounds on only the integrated pieces.
    std::optional<double> omitted_upper{}; ///< Independent sum over all gaps. Absent after failure.
};
/// @brief Split at known provider changes and integrate supported pieces under one work budget.
/// @param pieces Sorted nonoverlapping intervals and their one-sided rate providers.
/// @param window Requested offsets relative to the same origin.
/// @param radius Positive spherical radius.
/// @param options Shared call and node limits.
/// @return Coverage with explicit omissions or a malformed-input error.
[[nodiscard]] std::expected<Coverage, Error> integrate_supported(std::span<const Piece> pieces,
                                                                 Window window,
                                                                 HardBodyRadius radius,
                                                                 Options options);

/// @brief Integrate supplied pieces with separate independent bounds on excluded gaps.
/// @param pieces Sorted nonoverlapping intervals at one common time origin.
/// @param window Requested time offsets in seconds.
/// @param radius Positive spherical radius.
/// @param options Shared call and node limits.
/// @param omissions Sorted bounds, each matching a complete uncovered gap exactly.
/// @return Separate supported integral and omission evidence, or a malformed-input error.
[[nodiscard]] std::expected<Coverage, Error>
integrate_supported(std::span<const Piece> pieces, Window window, HardBodyRadius radius,
                    Options options, std::span<const Omission> omissions);

/**
 * @brief Validate the joint covariance and condition the velocity on position.
 * @param state Cartesian Gaussian at one epoch.
 * @return Conditional field with the residual velocity covariance, or a validation fault.
 */
[[nodiscard]] std::expected<Flow, Error> condition(const Gaussian& state) noexcept;

/// @brief Condition an orbital relative distribution for an ephemeris rate calculation.
/// @param state Unmodified Cartesian Gaussian at this evaluation time.
/// @param radius Combined hard-body radius in meters.
/// @param policy CARA position flooring and directional limits, or strict Gaussian validation.
/// @param[in,out] diagnostics Position matrix decisions accumulated during this assessment.
/// @return A conditional flow retaining the raw velocity residual or a validation fault.
[[nodiscard]] std::expected<Flow, Error> condition_orbital(const Gaussian& state,
                                                           HardBodyRadius radius,
                                                           Conditioning policy,
                                                           Remediation& diagnostics) noexcept;

/// @brief Evaluate a single ephemeris rate with the requested covariance policy.
/// @param state Unmodified Cartesian Gaussian at this evaluation time.
/// @param radius Combined hard-body radius in meters.
/// @param surface Angular integration limits.
/// @param policy CARA position flooring and directional limits, or strict Gaussian validation.
/// @param[in,out] diagnostics Position decisions and directional limits accumulated so far.
/// @return Rate per second and angular diagnostics, or an explicit fault.
[[nodiscard]] std::expected<Rate, Error> instantaneous_orbital(const Gaussian& state,
                                                               HardBodyRadius radius,
                                                               Surface surface, Conditioning policy,
                                                               Remediation& diagnostics) noexcept;

/// @brief Propagate a ballistic joint Gaussian before conditioning the velocity.
/// @param arc Valid epoch distribution with deterministic mean acceleration.
/// @param time_s Offset from the epoch in SI seconds.
/// @return Propagated distribution, or a state or covariance validation error.
[[nodiscard]] std::expected<Gaussian, Error> gaussian_at(const Arc& arc, double time_s) noexcept;

/**
 * @brief Obtain the conditional field of a ballistic error model at one time.
 * @param arc Epoch distribution and deterministic acceleration.
 * @param time_s SI seconds from the arc epoch.
 * @return Propagated field or a validation fault.
 */
[[nodiscard]] std::expected<Flow, Error> state_at(const Arc& arc, double time_s) noexcept;

/**
 * @brief Check the settings for finite time integration.
 * @param options Caller-provided work limits and tolerances.
 * @return True if the settings are valid, without checking achievable convergence.
 */
[[nodiscard]] bool valid(Options options) noexcept;

/**
 * @brief Compute Gaussian inward flux through a sphere centered at zero separation.
 * @param state Relative distribution at one time.
 * @param radius Combined hard-body radius in meters.
 * @param surface Angular refinement settings.
 * @return Rate and angular diagnostics or an explicit fault.
 */
[[nodiscard]] std::expected<Rate, Error> instantaneous(Gaussian state, HardBodyRadius radius,
                                                       Surface surface = {}) noexcept;

/**
 * @brief Eliminate time after a second-order expansion of the negative log position density.
 * @param arc Local relative Gaussian motion at epoch zero.
 * @param radius Combined hard-body radius in meters.
 * @param surface Angular refinement settings.
 * @param probability Explicit additional interpretation of the count.
 * @return Approximate expected entries over all time and temporal moments or an explicit fault.
 */
[[nodiscard]] std::expected<Approximation, Error>
hall_2d(Arc arc, HardBodyRadius radius, Surface surface = {},
        Probability probability = Probability::count_only) noexcept;

/**
 * @brief Integrate inward rates on a deterministic time-dependent Gaussian flow.
 * @param path Provider of conditional Gaussian states throughout the window.
 * @param window Ordered offsets in seconds.
 * @param radius Combined hard-body radius in meters.
 * @param options Initial spacing, tolerances, work limits and probability interpretation.
 * @return Time history, estimated entries and peaks or a typed fault.
 * @pre The provider describes a consistent differentiable process and is deterministic.
 */
[[nodiscard]] std::expected<History, Error> integrate(const Path& path, Window window,
                                                      HardBodyRadius radius, Options options);

/**
 * @brief Integrate a constant-acceleration mean with ballistic Gaussian state errors.
 * @param arc Local motion and joint covariance at epoch zero.
 * @param window Ordered offsets in seconds.
 * @param radius Combined hard-body radius in meters.
 * @param options Initial spacing, tolerances, work limits and probability interpretation.
 * @return Time history, estimated entries and peaks or a typed fault.
 */
[[nodiscard]] std::expected<History, Error> integrate(Arc arc, Window window, HardBodyRadius radius,
                                                      Options options);

/**
 * @brief Interpret a finite nonnegative integrated count using an explicit model.
 * @param nc Expected number of inward crossings.
 * @param interpretation Additional assumption supplied by the caller.
 * @return Raw count and labeled probability evidence or a typed fault.
 */
[[nodiscard]] std::expected<Evidence, Error> interpret(double nc,
                                                       Probability interpretation) noexcept;

} // namespace conjkit::rates
