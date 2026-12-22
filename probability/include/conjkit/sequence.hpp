/**
 * @file sequence.hpp
 * @brief Conditional ground studies with separate attempted and adopted methods.
 * @author Watson
 */
#pragma once
#include <conjkit/contracts.hpp>
#include <conjkit/digest.hpp>
#include <conjkit/rates.hpp>
#include <conjkit/sampling.hpp>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

/// @brief Native study selection on typed, caller-supplied stage diagnostics.
namespace conjkit::sequence {
/// @brief Contract revision independent of the reference implementation.
inline constexpr std::string_view revision = "conjkit-sequence-v3";
/// @brief Optional execution controls for one stage.
enum class Mode {
    automatic, ///< Run according to the preceding diagnostics.
    prevent,   ///< Forbid this stage.
    force      ///< Request this stage and its prerequisites.
};
/// @brief Method identifiers in tenths for exact serialization.
enum class Code {
    none = 0,                  ///< No analytical quantity available.
    plane = 10,                ///< Computed or supplied plane probability.
    scaled = 11,               ///< Log-adjusted proxy.
    upper = 15,                ///< Supplied upper proxy.
    reduced = 20,              ///< Time-reduced entry count.
    reduced_full = 25,         ///< Full spherical reduction.
    reduced_plane = 26,        ///< Plane approximation used for the reduced count.
    integrated = 30,           ///< Time history integrated over the usual window.
    extended = 35,             ///< Time history integrated over the extended window.
    plane_substitution = 36,   ///< A 3D attempt retained the reduced result.
    sample = 40,               ///< Native Monte Carlo fraction.
    external = 50,             ///< Imported external simulation fraction.
    independent_enclosure = 60 ///< Independent overlap proof, never a selector output.
};
/// @brief The event being measured.
enum class Predicate {
    overlap, ///< Occupancy at any instant, including the start.
    entry,   ///< Inward crossing, excluding initial occupancy.
    plane    ///< Intersection with the local encounter disk.
};
/// @brief The requested or computed quantity, independent of the method.
enum class Quantity {
    probability, ///< Probability of the stated predicate.
    entries,     ///< Expected number of inward crossings, potentially above one.
    frequency,   ///< Statistical frequency and its limits.
    proxy,       ///< Diagnostic transformation.
    unavailable  ///< No quantity produced.
};
/// @brief Shape of the temporal support.
enum class Support {
    unknown,  ///< Legacy result without an authoritative domain.
    plane,    ///< A local plane. No finite integration interval.
    all_time, ///< Analytical reduction over the real line.
    interval, ///< A single ordered interval.
    intervals ///< Explicitly covered pieces, possibly with gaps.
};
/// @brief Trajectory model used by this method.
enum class Provider {
    unknown,    ///< No authenticated source model.
    ephemeris,  ///< Supplied trajectory.
    encounter,  ///< Rectilinear projection at closest approach.
    kepler,     ///< Analytical two-body calculation.
    simulation, ///< Native trials.
    external    ///< Imported fixed-size trials.
};
/// @brief One piece of physical time support, relative to its own exact origin.
struct Interval {
    Instant origin{};         ///< Reference TAI nanoseconds before adding either offset.
    double begin_s{};         ///< Actual first offset in seconds.
    double end_s{};           ///< Actual last offset in seconds.
    bool include_begin{true}; ///< Lower endpoint is included.
    bool include_end{true};   ///< Upper endpoint is included.
    /// @brief Compare the original offsets, without widening to whole nanoseconds.
    /// @param other Second interval.
    /// @return True for identical offsets and physical endpoint conventions.
    bool operator==(const Interval& other) const noexcept = default;
};
/// @brief Physical identities and provenance fixed before numerical execution.
struct Identity {
    std::uint64_t primary{};            ///< Ordered protected object.
    std::uint64_t secondary{};          ///< Other object.
    std::uint64_t primary_revision{};   ///< Protected trajectory revision.
    std::uint64_t secondary_revision{}; ///< Other trajectory revision.
    double radius_m{};                  ///< Combined radius in meters.
    Provider provider{};                ///< Physical trajectory source.
    digest::Hash domain{};              ///< Scenario trajectory or study digest.
    digest::Hash dependence{};          ///< Joint error model.
    digest::Hash transport{};           ///< Propagation or interpolation contract.
    digest::Hash options{};             ///< Numerical settings and method revision.
    digest::Hash assumptions{};         ///< Accepted physical assumptions.
    digest::Hash provenance{};          ///< Independently authorized producer or calculation.
    /// @brief Check both revisions and every model identity.
    /// @param other Independently supplied identity.
    /// @return Exact identity agreement.
    bool operator==(const Identity& other) const noexcept = default;
};
/// @brief Fixed-trial design. Imported products retain the exact integer radius too.
struct Design {
    std::uint64_t trials{};    ///< Predeclared number of trials.
    double confidence{};       ///< Marginal confidence level.
    std::uint64_t seed{};      ///< Native counter seed, or zero for imports.
    std::uint64_t radius_um{}; ///< Imported radius, otherwise zero.
    /// @brief Check the immutable trial design.
    /// @param other Independently supplied design.
    /// @return True for the same fixed study.
    bool operator==(const Design& other) const noexcept = default;
};
/// @brief Event, model and time support. Only intervals use the covering bracket.
struct Domain {
    digest::Hash run{};              ///< Immutable study manifest.
    std::uint64_t event{};           ///< Event or visit within the ordered population.
    std::uint64_t scenario{};        ///< Nominal or alternative trajectory.
    Instant begin{};                 ///< First covering TAI instant for a finite domain.
    Instant end{};                   ///< Last covering TAI instant for a finite domain.
    Code method{};                   ///< Estimator code.
    digest::Hash model{};            ///< Physical model revision.
    Predicate predicate{};           ///< Physical predicate.
    Quantity quantity{};             ///< Units and meaning of the measured quantity.
    Support support{};               ///< Shape of time support.
    Identity identity{};             ///< Source and assumption bindings.
    std::optional<Instant> origin{}; ///< Exact reference epoch.
    double offset_s{};               ///< Local plane or density peak offset from that epoch.
    std::vector<Interval> pieces{};  ///< Actual relative intervals when available.
    std::optional<Design> design{};  ///< Fixed sample design if applicable.
    /// @brief Match exact intervals as well as scientific identity.
    /// @param other Independent domain.
    /// @return True for exact agreement.
    bool operator==(const Domain& other) const noexcept = default;
};
/// @brief Domain frozen from a roster before reading a result.
struct RequestedDomain {
    Domain scope; ///< Requested identity and predicate.
};
/// @brief Domain returned by a stage after applying its model and window rules.
struct EvaluatedDomain {
    Domain scope; ///< Actual calculation, never inferred from a request.
};
/// @brief Cover the actual offsets by rounding outward before adding to the TAI origin.
/// @param offsets Evaluated seconds relative to the supplied origin.
/// @return Checked nanosecond bracket or absence for invalid or unrepresentable values.
[[nodiscard]] std::optional<TcaWindow> covering(Interval offsets) noexcept;
/// @brief Dimensionless applicability measurements or upper cutoffs.
struct Indicators {
    double extended{};   ///< Duration relative to reference duration.
    double offset{};     ///< Largest time offset relative to its reference.
    double inaccurate{}; ///< Method-specific accuracy indicator.
    bool covariance{};   ///< Positive definiteness issue.
};
/// @brief Form the plane usage diagnostics from a caller's encounter window and correction model.
/// @param interval Encounter limits in seconds relative to TCA.
/// @param period_s Shorter orbital period in seconds.
/// @param log_factor Natural logarithm of the probability correction.
/// @param covariance Any nonpositive definite input or relative position covariance.
/// @return Bounded indicators or no value for unavailable diagnostics.
[[nodiscard]] std::optional<Indicators> applicability(rates::Window interval, double period_s,
                                                      double log_factor, bool covariance) noexcept;
/// @brief Compare two estimates by their absolute difference divided by the mean.
/// @param a Nonnegative first estimate.
/// @param b Nonnegative second estimate.
/// @return Symmetric relative disagreement or no value for invalid estimates.
[[nodiscard]] std::optional<double> disagreement(double a, double b) noexcept;
/// @brief Controls, priors and applicability evidence for a single study.
struct Plan {
    std::optional<Indicators> usage{};      ///< Missing plane diagnostics request escalation.
    std::optional<double> first{};          ///< Supplied plane probability.
    std::optional<double> upper{};          ///< Preferred proxy if available.
    std::optional<double> log_correction{}; ///< Natural log adjustment for a secondary proxy.
    bool recompute{};                       ///< Always call the plane engine.
    bool proxy{true};                       ///< Record diagnostic proxies after a plane violation.
    Mode reduction{Mode::automatic};        ///< Time reduction control.
    Mode integral{Mode::automatic};         ///< Time integration control.
    Mode sample{Mode::prevent};             ///< Sampling is disabled by default.
    std::optional<bool> full_window{};      ///< Override the extended-window request.
    double sample_at{1.};                   ///< Inclusive probability trigger.
    double proxy_at{1e-10};                 ///< Diagnostic cutoff only. No effect on adoption.
    Indicators plane_cut{.02, .01, .02};    ///< Plane usage limits.
    Indicators reduction_cut{.05, .1, .1};  ///< Reduced count usage limits.
    Indicators integral_cut{.5, .75, .01};  ///< Integral usage limits.
    double small_count{1e-15}; ///< Angular exception when the reduction comparison does not apply.
    std::optional<double> sample_relative_target{}; ///< Required relative precision for adoption.
    std::optional<EvaluatedDomain> plane_domain{};  ///< Actual local projection or supplied prior.
};
/// @brief Successful two-dimensional count calculation.
struct Reduction {
    rates::Evidence estimate; ///< Raw count and explicit probability interpretation.
    Indicators usage;         ///< Diagnostics of this approximation.
    Code method;              ///< One of the three reduction variants.
    std::optional<double> plane_alternative{}; ///< Alternative count for large-radius testing.
    std::optional<EvaluatedDomain> domain{};   ///< Domain of the reduction, not the integration.
};
/// @brief Successful time integration.
struct Integral {
    rates::Evidence estimate;                ///< Raw count and explicit probability interpretation.
    Indicators usage;                        ///< Integration diagnostics.
    std::optional<EvaluatedDomain> domain{}; ///< Actual integration domain.
};
/// @brief Fixed-size Bernoulli study with an optional external product identity.
struct Sample {
    sampling::Counts counts;                 ///< Observed trials and hits.
    double confidence;                       ///< Marginal confidence for the limits.
    std::optional<digest::Hash> external{};  ///< SHA-256 of imported product bytes if external.
    std::optional<EvaluatedDomain> domain{}; ///< Actual sampled domain and trial design.
    std::optional<Instant> created{};        ///< Creation time reported by the producer.
    std::optional<Instant> received{};       ///< Import receipt time from the archive.
};
/// @brief Execution status retained even when a later method succeeds.
enum class State {
    idle,               ///< No request for this stage.
    prevented,          ///< The plan forbids this stage.
    missing,            ///< No engine or no legacy result.
    supplied,           ///< A prior was used.
    success,            ///< A stage returned a usable quantity.
    rounded_one,        ///< A supported high probability rounded to one.
    saturation,         ///< Unsupported saturation during evaluation.
    underflow,          ///< Probability below the supported range.
    invalid_covariance, ///< Covariance contract failed.
    unsupported,        ///< Input outside the model.
    convergence,        ///< Iteration or quadrature failure.
    budget,             ///< Work limit exhausted.
    rejected            ///< External evidence or callback rejected.
};
/// @brief Method that originated or resolved a review reason.
enum class Stage {
    plane,     ///< Projected encounter geometry.
    reduction, ///< Reduced encounter model.
    integral,  ///< Full integration.
    sample     ///< Statistical trials.
};
/// @brief Scope of a limitation.
enum class Impact {
    method, ///< A limitation of a specific numerical approximation.
    inputs, ///< Problem with shared inputs, independent of the adopted method.
    output  ///< A required quantity, range check or precision goal is unresolved.
};
/// @brief Diagnostic retained even if another stage resolves it.
enum class Issue {
    missing_support, ///< Missing applicability information or provider.
    span,            ///< Duration or time offset outside the method limits.
    accuracy,        ///< Approximation or refinement indicator outside the limits.
    covariance,      ///< Common covariance warning.
    execution,       ///< A calculation failed or was unusable.
    saturation,      ///< Numerical saturation without supporting evidence.
    count_only,      ///< The requested probability is absent.
    precision        ///< Sample has insufficient or undefined precision.
};
/// @brief One review condition and the stage, if any, that superseded it.
struct Reason {
    Stage stage;                        ///< Stage where this condition arose.
    Impact impact;                      ///< Which subsequent estimates it affects.
    Issue issue;                        ///< Persistent condition.
    State state;                        ///< Numerical or execution status.
    std::optional<Stage> resolved_by{}; ///< Successor addressing this specific condition.
};
/// @brief Export the exact ordered native review history as a JSON array.
/// @param reasons Stage-specific, shared-input and output reasons.
/// @return Numeric identifiers and resolution stage, or null if unresolved.
[[nodiscard]] std::string encode_reasons(std::span<const Reason> reasons);
/// @brief A callback result with a reason even when the value is absent.
/// @tparam T Successful result type.
template <class T> class Outcome {
    std::optional<T> data_; ///< Original successful quantity.
    State state_;           ///< Execution result.
  public:
    /// @brief Accept a legacy optional conservatively.
    /// @param x An empty result leaves the calculation unresolved.
    Outcome(std::optional<T> x = {}) : data_(x), state_(x ? State::success : State::missing) {}
    /// @brief Accept a successful calculation.
    /// @param x Computed value.
    /// @param rounded Whether a supported probability rounded to one.
    Outcome(T x, bool rounded = false)
        : data_(x), state_(rounded ? State::rounded_one : State::success) {}
    /// @brief Preserve a known failure without a probability.
    /// @param why Error state. Invalid success codes become rejections.
    Outcome(State why)
        : state_(why == State::missing || (why >= State::saturation && why <= State::rejected)
                     ? why
                     : State::rejected) {}
    /// @brief Save the result and its reason together.
    /// @param[out] state Destination trace field.
    /// @return Successful quantity or an empty optional.
    [[nodiscard]] std::optional<T> record(State& state) const {
        state = state_;
        return data_;
    }
};
/// @brief Lazy providers for one encounter. A missing function or empty return indicates failure.
struct Engines {
    std::function<Outcome<double>()> plane;          ///< Compute the first probability.
    std::function<Outcome<Reduction>()> reduction;   ///< Compute the reduced count.
    std::function<Outcome<Integral>(bool)> integral; ///< Integrate, accepting the full-window flag.
    std::function<Outcome<Sample>()> sample; ///< Run trials or load checked external evidence.
    bool independent_sample{}; ///< Sampling engine independent of unusable shared covariance.
    bool invalid_velocity_covariance{}; ///< Retain plane evidence and prevent advanced stages.
};
/// @brief Common precision verdict across all supported trial sources.
using Precision = sampling::Precision;
/// @brief Complete trace for one admissible study, including failed calls.
struct Trace {
    State plane_state{State::idle};        ///< First estimate state.
    State reduction_state{State::idle};    ///< Count reduction state.
    State integral_state{State::idle};     ///< Integrated count state.
    State sample_state{State::idle};       ///< Trial execution state before precision tests.
    bool supplied{};                       ///< Used supplied plane probability.
    bool plane_attempted{};                ///< Requested a new plane calculation.
    bool reduction_attempted{};            ///< Requested the two-dimensional count.
    bool integral_attempted{};             ///< Requested time integration.
    bool full_window{};                    ///< Requested an extended integration window.
    bool sample_attempted{};               ///< Requested sampling.
    bool applicability_review{};           ///< Applicability issues independent of trial precision.
    std::optional<double> sample_target{}; ///< Predeclared relative target actually used.
    bool review{
        true}; ///< Unresolved final diagnostic, failed final attempt or missing probability.
    std::optional<double> first{};            ///< Initial result if successful.
    std::optional<double> proxy{};            ///< Diagnostic proxy, excluded from decisions.
    Code proxy_method{Code::none};            ///< Origin of a diagnostic proxy.
    bool proxy_above_cut{};                   ///< Diagnostic comparison to proxy_at.
    std::optional<Reduction> reduction{};     ///< Successful reduction, even after escalation.
    std::optional<Integral> integral{};       ///< Successful integration, even after substitution.
    std::optional<Sample> sample{};           ///< Completed sampling observations.
    std::optional<sampling::Limits> limits{}; ///< Available one-sided limits.
    std::optional<sampling::Limits>
        central_endpoints{};                 ///< Central limits with marginal coverage (1+c)/2.
    std::optional<double> sample_fraction{}; ///< Observed fraction even for inadequate precision.
    Precision precision{Precision::unavailable};    ///< Outcome of the common precision policy.
    std::optional<sampling::Error> limit_failure{}; ///< Cause of unavailable confidence limits.
    Code analytical{Code::none};                    ///< Last analytical adoption before sampling.
    Code adopted{Code::none};   ///< Final adoption, possibly still a count only.
    std::optional<double> pc{}; ///< Probability only if supported by the adopted method.
    std::optional<EvaluatedDomain> plane_domain{}; ///< Actual plane projection if known.
    std::vector<Reason> reasons{}; ///< Conditions in discovery order, including resolved ones.
    /// @brief Select the original stage domain including the source of substitutions.
    /// @return Actual stage metadata or null for a legacy or unknown result.
    [[nodiscard]] const EvaluatedDomain* domain() const noexcept;
};
/// @brief Rejected requests and inconsistent provider data.
enum class Error {
    invalid_plan,  ///< Conflicting controls or invalid inputs.
    invalid_result ///< Provider returned a malformed estimate.
};

/// @brief Name a sequence failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_plan:
        return "invalid_plan";
    case Error::invalid_result:
        return "invalid_result";
    }
    return "unknown";
}
/// @brief Execute a versioned sequence without treating an expected count as a probability.
/// @param plan Options and plane diagnostics.
/// @param engines Lazy methods sharing one encounter and provenance record.
/// @return Attempt and adoption trace, or a contract violation.
[[nodiscard]] std::expected<Trace, Error> run(const Plan& plan, const Engines& engines);
} // namespace conjkit::sequence
