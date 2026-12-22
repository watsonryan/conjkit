/**
 * @file uncertainty.hpp
 * @brief Common-mode covariance correction and separate or common scale studies.
 * @author Watson
 */
#pragma once
#include <conjkit/encounter.hpp>
#include <conjkit/foster.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/rates.hpp>
#include <conjkit/radius.hpp>
#include <optional>
#include <string_view>
#include <vector>

/// @brief Alternative uncertainty models for explicitly prepared, short encounters.
namespace conjkit::uncertainty {
/// @brief Scalar density uncertainty and linear response in one object's inertial frame.
struct Driver {
    double sigma;       ///< Standard deviation of the fractional density error.
    Vec3 sensitivity_m; ///< Position change in meters per unit fractional density error.
};
/// @brief One projected model with the integration outcome kept distinct.
struct Model {
    encounter::Prepared geometry; ///< Position and covariance in the encounter plane.
    std::expected<pc::Estimate, pc::Error> disk; ///< Disk probability or a typed numerical error.
};
/// @brief Evidence retained for a supplied common-mode correction.
struct Correction {
    Driver primary;                   ///< Primary sensitivity and standard deviation.
    Driver secondary;                 ///< Secondary sensitivity and standard deviation.
    double correlation;               ///< Correlation coefficient of the two density errors.
    encounter::CrossCovariance cross; ///< Inertial cross-covariance in square meters.
    Model independent;                ///< Uncorrected result.
    Model corrected;                  ///< Corrected result.
};
/// @brief Invalid uncertainty model or request.
enum class Error {
    invalid,    ///< Nonfinite or inconsistent input.
    residual,   ///< A supplied common mode exceeds the marginal covariance.
    covariance, ///< Invalid marginal or joint covariance.
    numerical   ///< The requested change is outside the representable range.
};

/// @brief Name an uncertainty failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid:
        return "invalid";
    case Error::residual:
        return "residual";
    case Error::covariance:
        return "covariance";
    case Error::numerical:
        return "numerical";
    }
    return "unknown";
}
/// @brief Preserve the original error domain of the failing stage.
using Failure = std::variant<Error, encounter::Error, pc::Error, rates::Error, pc::FosterError>;
/// @brief Form a density-induced cross block and evaluate both error models.
/// @param a Primary state and full marginal position covariance.
/// @param b Secondary state and full marginal position covariance.
/// @param limits Explicit validity limits for the rectilinear approximation.
/// @param radius Combined positive radius in meters.
/// @param first Primary density parameters in the state frame.
/// @param second Secondary density parameters in the state frame.
/// @param rho Correlation of the two standardized density errors in [-1,1].
/// @return Both projections with disk outcomes or the invalid model or projection stage.
[[nodiscard]] std::expected<Correction, Failure>
correlate(const encounter::Object& a, const encounter::Object& b, encounter::Limits limits,
          HardBodyRadius radius, Driver first, Driver second, double rho) noexcept;
/// @brief Cartesian covariance in SI, with position first and velocity last.
using conjkit::Matrix6;
/// @brief Explicit independence or a primary-row secondary-column cross covariance.
/// An empty choice is invalid. All blocks use the same epoch and inertial axes.
using Dependence = std::variant<std::monostate, encounter::Independent, Matrix6>;
/// @brief Complete density response. Uncertainty functions require common inertial axes.
struct StateDriver {
    double sigma; ///< Nonnegative standard deviation of fractional density error.
    std::array<double, 6> sensitivity; ///< Position (m) then velocity (m/s) per fractional error.
};
/// @brief Cartesian distribution of a single object, including the common driver.
struct State {
    rates::Gaussian distribution; ///< Absolute state and all three marginal covariance blocks.
    Instant epoch;                ///< Epoch of the mean, covariance and driver.
    encounter::Frame frame;       ///< Inertial frame shared by all inputs for this object.
};
/// @brief Disk estimates at the epoch with and without shared density error.
struct DensityStudy {
    StateDriver primary;      ///< Driver for the primary object.
    StateDriver secondary;    ///< Driver for the secondary object.
    double correlation;       ///< Correlation of the standardized errors.
    Matrix6 cross;            ///< Full primary-secondary block at the common epoch.
    rates::Gaussian baseline; ///< Independent-error relative state.
    rates::Gaussian adjusted; ///< Relative state with covariance P1 + P2 - X - Xᵀ.
    Model independent;        ///< Uncorrected position-only projection.
    Model corrected;          ///< Position-only projection with the same correction.
};
/// @brief Derive the Casali density cross block and check the residual marginals.
/// @param primary Complete primary marginal covariance in SI, including density uncertainty.
/// @param secondary Complete secondary marginal in the same inertial frame at the same epoch.
/// @param first Primary density driver.
/// @param second Secondary density driver.
/// @param rho Correlation of the two driver errors. One represents a shared density error.
/// @return Primary-row secondary-column cross covariance, or a driver or covariance error.
[[nodiscard]] std::expected<Matrix6, Failure>
cross_covariance(const Matrix6& primary, const Matrix6& secondary, StateDriver first,
                 StateDriver second, double rho = 1.) noexcept;
/// @brief Form the full relative Gaussian after checking the joint state covariance.
/// @param primary Primary absolute Gaussian in common inertial axes and SI units.
/// @param secondary Secondary absolute Gaussian at the same epoch and in the same frame.
/// @param model Explicit independence or primary-row secondary-column block.
/// @return Secondary minus primary, or invalid joint model or rate-conditioning error.
[[nodiscard]] std::expected<rates::Gaussian, Failure> relative(const rates::Gaussian& primary,
                                                               const rates::Gaussian& secondary,
                                                               const Dependence& model) noexcept;
/// @brief Apply density correlation to the full state and to the short-encounter projection.
/// @param a Primary inertial distribution.
/// @param b Secondary inertial distribution.
/// @param limits Validity limits for the rectilinear projection.
/// @param radius Positive combined hard-body radius in meters.
/// @param first Primary density uncertainty and sensitivity.
/// @param second Secondary density uncertainty and sensitivity.
/// @param rho Correlation of the two driver errors in [-1,1].
/// @return Both full states and disk outcomes, or a typed model or preparation error.
[[nodiscard]] std::expected<DensityStudy, Failure>
dcp(const State& a, const State& b, encounter::Limits limits, HardBodyRadius radius,
    StateDriver first, StateDriver second, double rho = 1.) noexcept;
/// @brief One symmetric projected covariance in square meters.
struct Block {
    double xx; ///< First variance.
    double xy; ///< Cross covariance.
    double yy; ///< Second variance.
};
/// @brief Independent errors in the same two plane axes.
struct Pair {
    std::array<double, 2> mean_m; ///< Fixed projected relative position.
    Block primary;                ///< Primary position error.
    Block secondary;              ///< Secondary position error.
};
/// @brief Which error contribution changes in a ground experiment.
enum class Object {
    neither,   ///< No replacement.
    primary,   ///< Modify only the primary.
    secondary, ///< Modify only the secondary.
    both       ///< Common scaling of both contributions.
};
/// @brief Frisbee rank-one replacement under a single-object uncertainty assumption.
struct Replacement {
    Object changed;              ///< Object with the replaced position covariance.
    double replacement_variance; ///< Assigned variance along the miss direction in square meters.
    pc::Plane plane;             ///< Combined covariance after the replacement.
    pc::Estimate estimate;       ///< Resulting circular probability estimate.
};
/// @brief Test the Frisbee replacement of one covariance along the miss direction.
/// @param pair Independent marginal position blocks in a common plane.
/// @param radius Combined positive radius in meters.
/// @return Numerical disk study or a domain error. No certified maximum is implied.
[[nodiscard]] std::expected<Replacement, Failure> frisbee(Pair pair,
                                                          HardBodyRadius radius) noexcept;
/// @brief Prepare independent plane marginals at the rectilinear closest approach.
/// @param a Primary state with inertial or RTN covariance.
/// @param b Secondary state in the same inertial frame at the same epoch.
/// @param limits Required validity limits for projecting the encounter.
/// @return Shared plane axes with the two contributions still separate, or a preparation error.
[[nodiscard]] std::expected<Pair, Failure>
project(const encounter::Object& a, const encounter::Object& b, encounter::Limits limits) noexcept;
/// @brief Project only the known marginal when the other covariance is missing.
/// @param known State and covariance for the known object.
/// @param other Other object's state in the same inertial frame at the same epoch.
/// @param limits Required rectilinear projection controls.
/// @return Mean miss and the single available projected covariance.
[[nodiscard]] std::expected<pc::Plane, Failure>
project(encounter::Object known, const CartesianState& other, encounter::Limits limits) noexcept;
/// @brief Estimate a single unknown covariance using the Frisbee miss-direction model.
/// @param known Mean miss and the available object's projected covariance.
/// @param radius Positive combined hard-body radius in meters.
/// @param missing Primary or secondary, naming the absent marginal.
/// @return Replacement along the miss, with zero added variance for squared distance at most one.
[[nodiscard]] std::expected<Replacement, Failure> frisbee(pc::Plane known, HardBodyRadius radius,
                                                          Object missing) noexcept;
/// @brief Frisbee replacement with full miss-aligned Foster integration evidence.
struct RegionReplacement {
    Object changed;              ///< Replaced object, or neither for an unchanged pair.
    double replacement_variance; ///< Variance added along the miss direction in square meters.
    pc::Plane plane;             ///< Combined plane before integration.
    pc::FosterEstimate estimate; ///< Selected hard-body region and quadrature evidence.
};
/// @brief Apply the two-marginal replacement rule to a selected Foster region.
/// @param pair Independent object covariances in one plane.
/// @param radius Positive combined radius in meters.
/// @param options Hard-body region and numerical integration controls.
/// @return Replacement and integrated probability or a typed failure.
[[nodiscard]] std::expected<RegionReplacement, Failure> frisbee(Pair pair, HardBodyRadius radius,
                                                                pc::FosterOptions options) noexcept;
/// @brief Assign a missing covariance and integrate a selected Foster region.
/// @param known Mean miss and the available projected marginal.
/// @param radius Positive combined radius in meters.
/// @param missing Identity of the missing object.
/// @param options Hard-body region and numerical integration controls.
/// @return Replacement and integrated probability or a typed failure.
[[nodiscard]] std::expected<RegionReplacement, Failure>
frisbee(pc::Plane known, HardBodyRadius radius, Object missing, pc::FosterOptions options) noexcept;
/// @brief Which one-dimensional scaling experiments to run.
enum class Scaling {
    common,    ///< Multiply both standard deviations by the same factor.
    primary,   ///< Scale the primary only.
    secondary, ///< Scale the secondary only.
    separate   ///< Run primary-only and secondary-only profiles and retain both.
};
/// @brief Controls for the dilution study and optional study of growing uncertainty.
struct DilutionOptions {
    Scaling scales{Scaling::common}; ///< Selected profiles.
    double tolerance{1.e-8};         ///< Target log-scale bracket width.
    double threshold{1.e-3};         ///< Required fractional gain, measured relative to the peak.
    unsigned budget{256};            ///< Maximum trial rows per profile, between 3 and 4096.
    bool search_growth{};            ///< Also seek a peak at factors above one for diagnostics.
};
/// @brief Reason for the mass recorded at a scale.
enum class Source {
    disk,   ///< Integrated positive definite disk model.
    limit,  ///< Analytical zero-sigma limit when no fixed noise remains.
    rounded ///< A Gaussian tail inequality establishes rounding to zero or one.
};
/// @brief One point of the dilution profile including the zero-scale limit.
struct ScaleSample {
    double sigma_factor; ///< Dimensionless multiplier on selected standard deviations.
    double probability;  ///< Integrated probability or a limiting value.
    Source source;       ///< Numerical source of the value.
};
/// @brief Numerical evidence retained for one scale search.
struct Profile {
    Object change;                     ///< Marginal or pair being scaled.
    std::vector<ScaleSample> trials{}; ///< Profile in evaluation order, nominal first.
    std::size_t peak{};                ///< First highest probability trial.
    bool converged{};                  ///< Endpoint resolved or selected log bracket refined.
    bool diluted{}; ///< Significant gain from shrinking the selected marginal or pair.
};
/// @brief Dilution flags and maximum with individual profiles for auditing.
struct Dilution {
    double nominal;                  ///< Probability for the original pair.
    std::vector<Profile> profiles{}; ///< Primary first for separate scaling.
    std::optional<unsigned>
        flags{}; ///< 10 primary, 1 secondary, 11 both, 0 neither. Absent if unresolved.
    std::optional<double> maximum_pc{}; ///< Highest diluted peak or nominal, absent if unresolved.
};
/// @brief Evaluate dilution with zero-scale limits, geometric bracketing and peak refinement.
/// @param pair Independent projected covariance blocks. At most one may be identically zero.
/// @param radius Positive combined hard-body radius in meters.
/// @param options Scale selection and work controls.
/// @return Profile diagnostics and resolved dilution result, or a typed input or disk error.
[[nodiscard]] std::expected<Dilution, Failure> dilution(Pair pair, HardBodyRadius radius,
                                                        DilutionOptions options = {});
/// @brief Bounded log-scale search options.
struct Search {
    Object change;    ///< Select primary, secondary or both.
    double minimum;   ///< Positive lower sigma factor at most one.
    double maximum;   ///< Upper sigma factor at least one.
    double tolerance; ///< Positive final log-scale bracket width.
    unsigned budget;  ///< Maximum number of trial evaluations, from 17 through 4096.
};
/// @brief One tested scale, with failures retained.
struct Trial {
    double sigma_factor;                             ///< Factor multiplying standard deviations.
    std::expected<pc::Estimate, pc::Error> estimate; ///< Disk outcome.
};
/// @brief Search result, including all sampled factors and the original estimate.
struct Maximum {
    pc::Estimate nominal;      ///< Unchanged probability estimate and diagnostics.
    std::vector<Trial> trials; ///< Evaluation order including any numerical fault.
    std::size_t peak{};        ///< Best successful row including the unit factor.
    bool converged{}; ///< Selected bracket refined to tolerance, with no failed evaluations.
    bool diluted{}; ///< Converged peak at lower scale exceeds nominal by more than 1e-12 relative.
};
/// @brief Refine a sampled peak over a bounded interval of standard deviation factors.
/// @param pair Independent marginal position blocks.
/// @param radius Positive combined radius in meters.
/// @param options Allowed scale range and numerical work.
/// @return Full study, including partial results, or a plan or nominal model error.
[[nodiscard]] std::expected<Maximum, Failure> maximum(Pair pair, HardBodyRadius radius,
                                                      Search options);
} // namespace conjkit::uncertainty
