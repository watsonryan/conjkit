/**
 * @file multistep.hpp
 * @brief Select and execute native conjunction methods from a common orbital distribution.
 * @author Watson
 */
#pragma once
#include <conjkit/bfmc.hpp>
#include <conjkit/encounter.hpp>
#include <conjkit/hall.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/io/transport.hpp>
#include <conjkit/simulation.hpp>
#include <conjkit/uncertainty.hpp>
#include <variant>

/// @brief End-to-end selection with derived applicability and retained stage evidence.
namespace conjkit::multistep {
/// @brief The same physical event for every stage. An all-zero cross block declares independence.
/// @details Supply each object's covariance once, in the axes of its source. For RTN axes,
/// run() checks the zero patterns and projects the plane in those axes and derives the inertial
/// blocks itself. A covariance rotated from RTN beforehand can lose an exact null velocity mode
/// to rounding.
struct Study {
    hall::Encounter encounter{}; ///< Inertial states, both object covariances in covariance_basis,
                                 ///< the inertial cross block, radius and gravity, all in SI.
    Instant epoch{}; ///< Common event epoch, also required to match any external product TCA.
    encounter::Frame frame{encounter::Frame::eme2000}; ///< Inertial axes shared by both states.
    encounter::Basis covariance_basis{
        encounter::Basis::inertial}; ///< Common inertial axes or each object's own RTN axes.
};
/// @brief Perturbed trajectories and numerical error controls for brute-force Monte Carlo.
struct Numerical {
    simulation::Model model{};           ///< Force model shared by all trials.
    simulation::Integrator integrator{}; ///< Step size, tolerances and work limits.
};
/// @brief Predeclared sampling policy for a native study.
struct Trials {
    std::uint64_t seed{};                  ///< Counter key.
    std::uint64_t trials{};                ///< Fixed positive sample size, required when enabled.
    double confidence{.95};                ///< Confidence used in binomial limits.
    std::optional<rates::Window> window{}; ///< Explicit limits or the latest analytical window.
    std::uint32_t max_intervals{8192};     ///< Per-trial search budget.
    std::variant<sdmc::Dynamics, Numerical> dynamics{
        sdmc::Dynamics::two_body}; ///< Propagation model.
    bool orbital_elements{
        true};               ///< Transform the Gaussian to equinoctial elements in Kepler modes.
    sdmc::Options options{}; ///< Time resolution, histogram and precision requirement.
};
/// @brief Independently pinned external product. Input bytes must remain alive until run returns.
struct External {
    std::string_view bytes; ///< Complete external product.
    bfmc::Request request;  ///< Scope, digest, receipt and work bounds.
};
/// @brief Density responses in the declared axes. A disabled stage assumes independence.
struct Density {
    uncertainty::StateDriver primary;   ///< Primary response and fractional standard deviation.
    uncertainty::StateDriver secondary; ///< Secondary response and fractional standard deviation.
    double correlation{1.};             ///< Correlation of the standardized density errors.
    bool plane{true};     ///< Apply to the nominal plane and its applicability calculation.
    bool reduction{true}; ///< Apply to analytical time reduction.
    bool integral{true};  ///< Apply to the 3D time history.
    bool sampling{true};  ///< Apply to the covariance factor for native trials.
    encounter::Basis basis{encounter::Basis::inertial}; ///< Common inertial or each object's RTN.
};
/// @brief Independent event identity needed before an external simulation can be adopted.
struct Binding {
    std::uint64_t primary;       ///< Ordered primary archive identity.
    std::uint64_t secondary;     ///< Ordered secondary archive identity.
    std::uint64_t event;         ///< Unique encounter identity within the paired history.
    digest::Hash manifest;       ///< Digest of the independently authorized simulation definition.
    std::uint64_t scenario{};    ///< Nominal or alternative trajectory identifier.
    digest::Hash model{};        ///< Frozen physical definition.
    sequence::Identity inputs{}; ///< Source revisions, transport and options.
};
/// @brief PcMultiStep velocity covariance quality checks, corresponding to levels 0, 1 and 2.
enum class VelocityCheck {
    none,              ///< Skip these quality checks. Numerical validation still applies.
    diagonal,          ///< Stop if all three velocity variances of either object vanish.
    diagonal_and_cross ///< Also stop if either position–velocity block is entirely zero.
};
/// @brief Exact zero patterns in one object's six-state covariance before stage selection.
struct VelocityQuality {
    bool zero_diagonal{}; ///< All three velocity variances are zero.
    bool zero_cross{};    ///< All nine position–velocity covariances are zero.
};
/// @brief Selection settings for one orbital distribution.
struct Options {
    sequence::Plan plan{}; ///< Stage policy and prior. Leave usage, upper and log correction empty.
    hall::Options
        orbit{}; ///< Orbit refinement controls. Use plan.full_window for window selection.
    encounter::Limits limits{1e-6, 60.}; ///< Speed and time-shift limits for linear projection.
    std::variant<std::monostate, Trials, External>
        sampling{};                    ///< Required for an enabled sample stage.
    std::optional<Binding> identity{}; ///< Required for an external sample product.
    std::optional<Density> density{};  ///< Alternative to prescribing a nonzero cross block.
    std::optional<std::size_t> diagnostic_samples{}; ///< Separate rate cap if selection skips 3D.
    pc::CovariancePolicy covariance_policy{
        pc::CovariancePolicy::cara}; ///< Shared policy, overriding orbit.conditioning.
    VelocityCheck velocity_check{
        VelocityCheck::diagonal_and_cross}; ///< Advanced-stage quality gate.
};
/// @brief Invalid common input or violated stage contract.
enum class Error {
    invalid_study,   ///< Nonfinite input, invalid frame, gravity, radius or covariance basis,
                     ///< or an RTN covariance that cannot be rotated.
    covariance,      ///< Joint covariance factorization failed.
    invalid_options, ///< Ambiguous stage controls, invalid plan or missing sampling policy.
    external_scope,  ///< Missing event identity or inconsistent external study scope.
    invalid_result   ///< Derived stage evidence violated the selector contract.
};
/// @brief Result from an optional stage. Empty means the stage was skipped.
/// @tparam Value Successful return type.
/// @tparam Failure Stage-specific failure type.
template <class Value, class Failure> using Stage = std::optional<std::expected<Value, Failure>>;

/// @brief Stage results and errors alongside the final selection and review status.
struct Result {
    std::optional<hall::Matrix6> density_cross{}; ///< Validated density cross block, if requested.
    sequence::Trace trace{}; ///< Adopted method, probability when available and review requirement.
    std::expected<hall::Assessment, hall::Error>
        assessment; ///< Derived applicability or its failure.
    std::expected<encounter::Prepared, encounter::Error> geometry; ///< Projection at linear TCA.
    Stage<pc::Estimate, pc::Error> plane{};       ///< Computed disk estimate if geometry permitted.
    Stage<hall::Result, hall::Error> reduction{}; ///< Time-reduced count with angular diagnostics.
    Stage<hall::Result, hall::Error> integral{};  ///< Numerical integration with raw rate history.
    Stage<sdmc::Estimate, sdmc::Failure> sample{}; ///< Native empirical estimate and precision.
    Stage<bfmc::Product, bfmc::Failure> product{}; ///< Checked external evidence or rejection.
    bool sampled_elements{}; ///< True for native Kepler draws in equinoctial elements.
    std::optional<orbital_sampling::Window> sample_window{}; ///< Executed native sampling interval.
    std::optional<hall::IntegrationWork> integral_work{};    ///< Attempted limits and rate costs.
    std::optional<pc::CovarianceAudit> covariance{};   ///< Calculated plane's variance diagnostics.
    std::array<VelocityQuality, 2> velocity_quality{}; ///< Primary then secondary input checks.
    bool quality_stop{}; ///< A velocity quality check stopped selection after the plane.
    Stage<hall::Result, hall::Error> diagnostic{}; ///< Optional rates excluded from selection.
    std::optional<hall::IntegrationWork> diagnostic_work{}; ///< Separate diagnostic costs.
    std::optional<sdmc::KeplerAudit> sampling_covariance{}; ///< Independent Kepler spectra.
};
/// @brief Convert one object's instantaneous density sensitivity without assuming a shared driver.
/// @param object Source object with a complete response in RTN coordinates.
/// @param basis Requested output axes.
/// @return Position and velocity response, or an error for missing or invalid inputs.
[[nodiscard]] std::expected<uncertainty::StateDriver, Error>
density_driver(const io::CdmObject& object, encounter::Basis basis) noexcept;

/// @brief Read a pair of density responses from a CDM with both sets of metadata present.
/// @param message Source message with instantaneous RTN sensitivities in SI.
/// @param basis Retain RTN inputs for projection or request inertial components for inspection.
/// @return Responses with unit correlation and all stages enabled, or invalid input.
[[nodiscard]] std::expected<Density, Error>
density_from_cdm(const io::Cdm& message, encounter::Basis basis = encounter::Basis::rtn) noexcept;

/// @brief Derive applicability and run each requested method without caller-provided callbacks.
/// @param study Common Cartesian orbital state distribution in SI.
/// @param options Selection policy, count interpretation, budgets and optional sampling method.
/// @return Stage trace with all evidence, or a rejected common input or plan.
[[nodiscard]] std::expected<Result, Error> run(const Study& study, const Options& options = {});
/// @brief Run a common-epoch orbital study directly on a decoded CDM with both state covariances.
/// @param message Two inertial states, RTN covariances and a positive combined HBR in SI.
/// @param table UTC to TAI offsets covering the CDM TCA.
/// @param dependence Explicit independence or the full cross block in common inertial axes.
/// @param options Selection policy and numerical controls.
/// @return Stage evidence or failure before a coherent study could be formed.
[[nodiscard]] std::expected<Result, Error>
run(const io::Cdm& message, const io::OffsetTable& table,
    const std::variant<encounter::Independent, hall::Matrix6>& dependence,
    const Options& options = {});
} // namespace conjkit::multistep
