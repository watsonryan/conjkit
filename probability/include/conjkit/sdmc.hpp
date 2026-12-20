/**
 * @file sdmc.hpp
 * @brief Fixed-size simple dynamics Monte Carlo with continuous contact and encounter timing.
 * @author Watson
 */
#pragma once

#include <conjkit/covariance_policy.hpp>
#include <conjkit/orbital_sampling.hpp>

/// @brief Seeded orbital and linear contact studies with fixed-size binomial evidence.
namespace conjkit::sdmc {
/// @brief A shared inertial epoch and two Cartesian SI states.
using Pair = orbital_sampling::Pair;
/// @brief Finite closed time interval and hard-body contact controls.
using Window = orbital_sampling::Window;
/// @brief Errors common to the deterministic encounter models.
using Error = orbital_sampling::Error;
/// @brief Stage failure retaining the global trial index when applicable.
using Failure = orbital_sampling::Failure;
/// @brief Joint factor in primary, secondary order.
using Matrix = orbital_sampling::Matrix;
/// @brief State covariance or primary-secondary cross covariance in position then velocity order.
using conjkit::Matrix6;

/// @brief Motion and sampling choices for simple dynamics.
enum class Dynamics {
    two_body,     ///< Elliptic Kepler motion using eccentric anomaly increments.
    alternate,    ///< Independent equinoctial eccentric longitude solve.
    rectilinear,  ///< Draw both positions and velocities and hold the velocities constant.
    position_only ///< Draw positions only and hold nominal velocities constant.
};

/// @brief Upper bound for fixed-storage contact histograms.
inline constexpr unsigned max_bins = 64;

/// @brief Common timing, reporting and accuracy settings.
struct Options {
    double time_tolerance_s{1e-8}; ///< Absolute tolerance for numerical root brackets.
    unsigned bins{1}; ///< Equal-duration bins from 1 to max_bins, left closed, final end included.
    double relative_target{.1}; ///< Target maximum relative offset of central confidence endpoints.
    /// @brief Compare settings for worker compatibility.
    /// @param other Second set of settings.
    /// @return True for equal fields.
    bool operator==(const Options& other) const noexcept = default;
};

/// @brief Equinoctial mean and choice of reference pole for one object's six sampling rows.
struct Elements {
    std::array<double, 6>
        values{}; ///< Mean motion in rad/s, af, ag, chi, psi, mean longitude in radians.
    int pole{1};  ///< Positive one for the north chart or negative one for the south chart.
    /// @brief Compare the mean and the reference pole.
    /// @param other Second set of mean elements.
    /// @return True for the same six coordinates and chart.
    bool operator==(const Elements& other) const noexcept = default;
};

/// @brief Immutable plan shared across worker ranges.
struct Study {
    orbital_sampling::Study
        ensemble; ///< Joint Gaussian, hard-body window, key, count and confidence.
    Dynamics dynamics{Dynamics::two_body}; ///< Motion and velocity sampling choices.
    Options options{};                     ///< Reporting controls.
    std::array<std::optional<Elements>, 2>
        elements{}; ///< Optional element means replacing the nominal states and specifying element
                    ///< units for the corresponding factor rows.
};

/// @brief Eigenvalues of one object's equinoctial covariance in the element coordinates.
struct ElementSpectrum {
    std::array<double, 6> original_eigenvalues{}; ///< Ascending signed eigenvalues.
    std::array<double, 6> adjusted_eigenvalues{}; ///< Eigenvalues after the selected policy.
    unsigned clipped{}; ///< Number of negative eigenvalues changed to zero.
    bool evaluated{};   ///< The eigensystem was resolved, including on strict rejection.
};

/// @brief Evidence for independent equinoctial draws, separate from joint Cartesian sampling.
struct KeplerAudit {
    pc::CovariancePolicy policy{}; ///< Condition each object separately or require definite inputs.
    std::array<ElementSpectrum, 2> objects{}; ///< Primary and secondary spectra.
};

/// @brief Per-trial states and events in seconds from the input epoch.
struct Trial {
    Pair initial{};      ///< Actual Cartesian draw before propagation.
    Pair closest{};      ///< Cartesian states at the global closest approach in the window.
    double closest_s{};  ///< Time of the closest approach, constrained to the window.
    double distance_m{}; ///< Euclidean separation at closest approach.
    std::optional<double> entry_s{}; ///< Earliest contact, including overlap at the left endpoint.
    bool initial_overlap{};          ///< Contact at the start of the requested window.
    std::uint32_t contacts{};        ///< Distinct entries, including any initial overlap.
    std::uint32_t intervals{};       ///< Search nodes visited.
    std::uint32_t accepted{}; ///< Accepted numerical integration steps for a numerical study.
    std::uint32_t rejected{}; ///< Rejected integration steps for a numerical study.
};

/// @brief Mergeable integer and time diagnostics for one or more complete trials.
struct Statistics {
    std::uint64_t initial_overlaps{}; ///< Trials overlapping at the start.
    std::uint64_t contacts{}; ///< All entries, including repeated passages and initial overlaps.
    std::array<std::uint64_t, max_bins>
        first{};                               ///< First contact counts by bin, one per hit trial.
    std::array<std::uint64_t, max_bins> all{}; ///< Entries per bin, including repeat passages.
    std::optional<double> earliest_s{};        ///< Earliest reported first contact.
    std::optional<double> latest_s{};          ///< Latest reported first contact.
    std::uint64_t boundary_minima{}; ///< Trials whose closest approach was at a window endpoint.
    std::uint64_t accepted{};        ///< Accepted numerical steps over the entire study.
    std::uint64_t rejected{};        ///< Rejected numerical steps over the entire study.
};

/// @brief Indexed worker result preserving the plan used for all of its samples.
/// @tparam Plan Concrete simple or numerical dynamics study.
template <class Plan> struct Partition {
    Plan study;                ///< Whole study shared by every worker.
    std::uint64_t first;       ///< Zero-based global starting index.
    sampling::Counts counts{}; ///< Successful trials and trials with one or more contacts.
    Statistics statistics{};   ///< Contact times and usage diagnostics.
};
/// @brief One simple dynamics worker range.
using Shard = Partition<Study>;

/// @brief Two-sided equal-tail Clopper-Pearson interval.
struct Interval {
    double lower;      ///< Lower endpoint.
    double upper;      ///< Upper endpoint.
    double confidence; ///< Requested joint coverage.
};

/// @brief Method usage diagnostics, independent of the estimated probability.
struct Usage {
    bool fixed_velocity{};  ///< Nominal velocities were retained in position-only mode.
    bool shared_noise{};    ///< Both objects used at least one common random coordinate.
    bool equinoctial{};     ///< One or both objects were drawn in element space.
    bool window_boundary{}; ///< Some minimum or initial overlap was on a window boundary.
    bool zero_hits{};       ///< The experiment only supplies an upper confidence limit.
};

/// @brief Complete fixed-size collision study.
struct Estimate {
    sampling::Counts counts; ///< Trials and trials with at least one contact.
    double probability;      ///< Fraction of trials with contact.
    sampling::Limits limits; ///< Separate one-sided limits at the requested confidence.
    Interval central;        ///< Two-sided interval at the requested confidence.
    bool meets_target; ///< Nonzero estimate and both central endpoints within the relative target.
    Statistics statistics; ///< Timing and usage diagnostics.
    Usage usage{};         ///< Assumptions and observations relevant to interpretation.
};

/// @brief Independent Bernoulli statistics for a sample or a first-contact bin.
struct Binomial {
    double probability;      ///< Observed fraction of hits.
    sampling::Limits limits; ///< Two separate one-sided limits.
    Interval central;        ///< Joint two-sided interval at the same confidence.
};

/// @brief Invert exact binomial tails for a predeclared sample count.
/// @param counts Total trials and trials satisfying one Bernoulli event.
/// @param confidence Coverage probability between zero and one.
/// @return Empirical probability and Clopper-Pearson limits or a numerical or count error.
[[nodiscard]] std::expected<Binomial, sampling::Error> limits(sampling::Counts counts,
                                                              double confidence) noexcept;

/// @brief Specify exact binomial coverage through a symmetric normal probability.
/// @param counts Total trials and hits for one event.
/// @param sigma Positive number of standard deviations defining the requested coverage.
/// @return Exact binomial limits or a count or representability error.
[[nodiscard]] std::expected<Binomial, sampling::Error> sigma_limits(sampling::Counts counts,
                                                                    double sigma) noexcept;

/// @brief A prospective design evaluated using rounded expected hits.
struct Design {
    std::uint64_t trials; ///< Proposed fixed count.
    Interval central;     ///< Central interval assuming the nearest integer to expected hits.
    bool meets_target;    ///< Whether the proposed count satisfies the planned precision.
};

/// @brief Assemble and factor two full state marginals and their cross block.
/// @param primary Primary covariance in Cartesian SI units.
/// @param secondary Secondary covariance in the same frame.
/// @param cross Primary rows and secondary columns, e.g. a validated shared density contribution.
/// @return Joint factor or a covariance or arithmetic error.
[[nodiscard]] std::expected<Matrix, Error>
joint_factor(const Matrix6& primary, const Matrix6& secondary, const Matrix6& cross = {}) noexcept;

/// @brief Prepare independent Kepler draws using the CARA element-space zero floor.
/// @param study Cartesian means and sampling settings, with no factor or element means assigned.
/// @param covariance Independent symmetric Cartesian state covariances in SI units.
/// @param[out] audit Signed and adjusted eigenvalues of each evaluated element covariance.
/// @param policy Clip negative element eigenvalues to zero or reject nonpositive variances.
/// @return Element means and a block-diagonal Gaussian factor, or a preparation error.
[[nodiscard]] std::expected<Study, Error>
prepare_kepler(Study study, const std::array<Matrix6, 2>& covariance, KeplerAudit& audit,
               pc::CovariancePolicy policy = pc::CovariancePolicy::cara) noexcept;

/// @brief Convert selected Cartesian Gaussian rows to a first-order equinoctial distribution.
/// @param study Kepler plan in Cartesian coordinates.
/// @param change Objects to convert using the Hall reference pole convention.
/// @return Updated means and joint factor, or an invalid orbit or singular transformation error.
[[nodiscard]] std::expected<Study, Error> equinoctial(Study study, std::array<bool, 2> change = {
                                                                       true, true}) noexcept;

/// @brief Size a fixed trial budget using an anticipated event probability.
/// @param probability Planning probability in (0,1].
/// @param relative_target Desired relative endpoint error, strictly positive.
/// @param confidence Two-sided confidence in (0,1).
/// @param cap Maximum fixed size up to sampling::max_trials.
/// @return Tested prospective design, including a capped outcome, or a validation error.
[[nodiscard]] std::expected<Design, sampling::Error>
plan_trials(double probability, double relative_target, double confidence,
            std::uint64_t cap = sampling::max_trials) noexcept;

/// @brief Resolve a single prepared pair without drawing perturbations.
/// @param initial Inertial Cartesian states at the input epoch.
/// @param window SI encounter window and search budget.
/// @param dynamics Propagation method. Both linear modes use the supplied velocities.
/// @param time_tolerance_s Absolute numerical root tolerance in seconds.
/// @return Global closest approach, first contact and counts, or a typed failure.
[[nodiscard]] std::expected<Trial, Error> evaluate(const Pair& initial, const Window& window,
                                                   Dynamics dynamics,
                                                   double time_tolerance_s = 1e-8) noexcept;

/// @brief Reproduce one trial including its exact sampled Cartesian states.
/// @param study Predeclared plan.
/// @param index Global trial index in the study.
/// @return Per-trial geometry, events or a typed failure.
[[nodiscard]] std::expected<Trial, Error> trial(const Study& study, std::uint64_t index) noexcept;

/// @brief Run an independently assignable contiguous range on this worker.
/// @param study Predeclared plan.
/// @param first Zero-based starting index.
/// @param count Number of trials through sampling::max_shard_trials.
/// @return All observations or the first failure without a partial estimate.
[[nodiscard]] std::expected<Shard, Failure> sample(const Study& study, std::uint64_t first,
                                                   std::uint64_t count) noexcept;

/// @brief Reduce disjoint worker output with exact coverage of the planned trials.
/// @param study Expected study.
/// @param shards Ranges ordered by global index.
/// @return Complete fixed-size estimate or a partition or binomial failure.
[[nodiscard]] std::expected<Estimate, Failure> aggregate(const Study& study,
                                                         std::span<const Shard> shards) noexcept;

/// @brief Execute the full plan locally, with no stopping rule based on observed hits.
/// @param study Fixed ensemble, propagation method and reporting options.
/// @return Complete fixed-size estimate or the first failure.
[[nodiscard]] std::expected<Estimate, Failure> run(const Study& study) noexcept;
} // namespace conjkit::sdmc
