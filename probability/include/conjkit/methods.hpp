/**
 * @file methods.hpp
 * @brief Versioned method registry and ordered comparisons for projected ground studies.
 * @author Watson
 */
#pragma once

#include <conjkit/elrod.hpp>
#include <conjkit/foster.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/sampling.hpp>
#include <conjkit/scaling.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <ranges>
#include <span>
#include <string_view>
#include <variant>

/// @brief Ground study requests and typed method outcomes without automatic adoption.
namespace conjkit::methods {

/// @brief Pinned reference catalog revision, with execution unavailable.
inline constexpr std::string_view cara_revision = "4d1d54e69f8c425084c6b9dba0ff76ed9201badd";
/// @brief Version of the native method contracts, independent of the package release.
inline constexpr std::string_view native_revision = "conjkit-study-v2";

/// @brief Method and revision identity within this build. Persist names and revisions.
enum class Method : std::uint8_t {
    unknown,                  ///< Uninitialized request.
    disk,                     ///< Gaussian disk in principal coordinates.
    principal_square,         ///< Circumscribed square in principal coordinates.
    foster_circle,            ///< Gaussian disk in miss-aligned coordinates.
    foster_square,            ///< Circumscribed square in miss-aligned coordinates.
    foster_equal_area_square, ///< Equal-area square in miss-aligned coordinates.
    sample_disk,              ///< Fixed sample count with one-sided confidence limits.
    global_bound,             ///< Upper bound under common covariance scaling.
    Pc2D_Foster,              ///< Pinned reference encounter-plane method.
    PcElrod,                  ///< Pinned reference Elrod method.
    PcCircle,                 ///< Pinned reference circle method.
    PcCircleWithConjData,     ///< Pinned reference circle method with conjunction data.
    Pc_CovXCorr,              ///< Pinned reference cross-correlation correction.
    UsageViolationPc2D,       ///< Pinned reference applicability diagnostic.
    Pc2D_Hall,                ///< Pinned reference time-dependent 2D method.
    Pc3D_Hall,                ///< Pinned reference time-dependent 3D method.
    PcMultiStep,              ///< Pinned reference multistep method.
    PcMultiStepWithSDMC,      ///< Pinned reference multistep method with sampling.
    PcMultiStepWithPlots,     ///< Pinned reference multistep method with plots.
    Pc_SDMC,                  ///< Pinned reference sampling method.
    Pc_MC_Kep2body_parallel,  ///< Pinned reference parallel two-body sampling method.
    MC_Pc_limits,             ///< Pinned reference sampling limits.
    FrisbeeMaxPc,             ///< Pinned reference maximum probability method.
    PcDilution,               ///< Pinned reference dilution diagnostic.
    DilutionMaxPc,            ///< Pinned reference dilution maximum.
    Uc2D_Credibility,         ///< Pinned reference 2D credibility method.
    Uc3D_Credibility,         ///< Pinned reference 3D credibility method.
    EphPc,                    ///< Pinned reference ephemeris method.
    EphemerisPc,              ///< Pinned reference ephemeris method.
    uncertainty_correlate,    ///< Direct study through uncertainty::correlate.
    uncertainty_frisbee,      ///< Direct study through uncertainty::frisbee.
    uncertainty_maximum,      ///< Direct study through uncertainty::maximum.
    rates_instantaneous,      ///< Direct study through rates::instantaneous.
    rates_hall_2d,            ///< Direct study through rates::hall_2d.
    rates_integrate,          ///< Direct study through rates::integrate.
    ephemeris_pc_evaluate,    ///< Direct study through ephemeris_pc::evaluate.
    sequence_run,             ///< Direct study through sequence::run.
    sequence_applicability,   ///< Direct study through sequence::applicability.
    credibility_disk,         ///< Direct study through credibility::disk.
    credibility_sphere,       ///< Direct study through credibility::sphere.
    credibility_maximum,      ///< Direct study through credibility::maximum.
    orbital_sampling_sample,  ///< Direct study through orbital_sampling::sample.
    bfmc_read,                ///< Direct study through bfmc::read.
    principal_circle, ///< Fixed-order principal-axis circle with controlled adaptive fallback.
    elrod,            ///< Paired conditional Gaussian disk quadrature.
    principal_equal_area_square, ///< Equal-area principal square.
    hall_assess,                 ///< Derived orbital plane diagnostics.
    hall_two,                    ///< Orbit-derived analytical time reduction.
    hall_three,                  ///< Orbit-derived numerical entry history.
    sdmc_run,                    ///< Simple dynamics trial distribution.
    simulation_run,              ///< Numerically propagated trial distribution.
    multistep_run,               ///< Native orbital selection.
    uncertainty_dcp,             ///< Density correlation of the full state.
    uncertainty_dilution,        ///< Separate or common covariance scaling.
    credibility_peak,            ///< Continuous peak over an arc.
    diagnostics_circle,          ///< Disk and conjunction geometry diagnostics.
};

/// @brief Study family of a method or reference entry.
enum class Family : std::uint8_t {
    plane,          ///< Encounter-plane probability.
    correlation,    ///< Correlation or applicability.
    time_dependent, ///< Time-dependent encounter.
    composite,      ///< Conditional method sequence.
    sampling,       ///< Sampling or confidence limits.
    scaling,        ///< Scaling or maxima.
    credibility,    ///< Credibility assessment.
    ephemeris       ///< Ephemeris-based encounter.
};

/// @brief Implementation availability and permitted execution target.
enum class Access : std::uint8_t {
    unavailable, ///< Reference identity only. Execution unavailable.
    ground_study ///< Native ground comparison only.
};

/// @brief Data contract consumed by the local implementation.
enum class Input : std::uint8_t {
    unavailable,      ///< No local implementation.
    plane_and_radius, ///< Projected Gaussian and combined radius in SI units.
    density_disk,     ///< Paired states and density sensitivities.
    marginal_pair,    ///< Two projected position blocks.
    gaussian,         ///< Cartesian state with joint covariance.
    arc,              ///< Epoch distribution with acceleration.
    flow,             ///< Time-dependent Gaussian provider or arc.
    tracks,           ///< Piecewise state and covariance histories.
    providers,        ///< Conditional plan and stage providers.
    diagnostics,      ///< Time limits and a correction factor.
    plane_study,      ///< Plane with specialized numerical controls.
    samples,          ///< Time sequence of Cartesian distributions.
    orbits,           ///< Joint orbital trial plan.
    encounter,        ///< Full common-epoch Cartesian orbit distributions.
    product,          ///< External trial bytes and independent metadata.
};

/// @brief Permitted settings in a method request.
enum class OptionKind : std::uint8_t {
    unavailable, ///< Reference identity alone.
    none,        ///< No additional settings.
    principal,   ///< Optional principal disk controls, positive mode only.
    elrod,       ///< Optional quadrature bounds and covariance floor.
    foster,      ///< Optional orientation policy and refinement budget.
    sampling,    ///< Mandatory seed, sample count and confidence.
    specialized, ///< Typed options of the corresponding direct API.
};

/// @brief Meaning of the returned quantity.
enum class Output : std::uint8_t {
    none,        ///< No local output.
    disk,        ///< Disk mass estimate.
    square,      ///< Circumscribed square mass estimate.
    equal_area,  ///< Equal-area square mass estimate.
    sample,      ///< Empirical fraction and two one-sided confidence limits.
    upper_bound, ///< Upper bound for all positive common covariance scales.
    correction,  ///< Independent and corrected disk outcomes.
    replacement, ///< Single-object replacement study.
    peak,        ///< Sampled maximum and associated trials.
    rate,        ///< Instantaneous inward crossing rate.
    count,       ///< Expected entries with optional probability.
    history,     ///< Time integration diagnostics and entry counts.
    trace,       ///< Conditional adoption trace.
    usage,       ///< Applicability indicators.
    credibility, ///< Credibility diagnostic.
    trials,      ///< Trial counts for later aggregation or confidence limits.
    geometry,    ///< Disk estimate, relative geometry and covariance conditioning.
};

/// @brief Memory used in addition to caller-provided output records.
enum class Workspace : std::uint8_t {
    none,        ///< No executable implementation.
    fixed_local, ///< Bounded local workspace per sequential call.
    dynamic,     ///< Variable ground storage including any method callbacks.
};

/// @brief Applicable comparison type, with tolerances defined by individual studies.
enum class Comparator : std::uint8_t {
    none,              ///< Unavailable reference comparator.
    numerical,         ///< Compare like-region estimates using study tolerances.
    counts_and_limits, ///< Compare fixed-stream counts exactly and limits numerically.
    inequality,        ///< Check a model upper inequality.
    decisions,         ///< Compare attempts, adoption and review flags before numerical results.
};

/// @brief Native call surface. Availability of a command-line source is separate.
enum class Adapter : std::uint8_t {
    reference,  ///< Pinned identity without native execution.
    plane,      ///< Ordered projected requests through methods::evaluate.
    ephemeris,  ///< Supplied tracks through study::execute.
    specialized ///< Typed request through adapters::evaluate.
};

/// @brief Name a study family in the published registry.
/// @param value Registered category.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view name(Family value) noexcept {
    constexpr std::array<std::string_view, 8> names{"plane",       "correlation", "time_dependent",
                                                    "composite",   "sampling",    "scaling",
                                                    "credibility", "ephemeris"};
    const auto index = static_cast<std::size_t>(value);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief Name the data contract of a method in the published registry.
/// @param value Registered category.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view name(Input value) noexcept {
    constexpr std::array<std::string_view, 15> names{
        "unavailable",   "plane_and_radius", "density_disk",
        "marginal_pair", "gaussian",         "arc",
        "flow",          "tracks",           "providers",
        "diagnostics",   "plane_study",      "samples",
        "orbits",        "encounter",        "product"};
    const auto index = static_cast<std::size_t>(value);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief Name the settings a method accepts in the published registry.
/// @param value Registered category.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view name(OptionKind value) noexcept {
    constexpr std::array<std::string_view, 7> names{
        "unavailable", "none", "principal", "elrod", "foster", "sampling", "specialized"};
    const auto index = static_cast<std::size_t>(value);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief Name the quantity a method returns in the published registry.
/// @param value Registered category.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view name(Output value) noexcept {
    constexpr std::array<std::string_view, 17> names{
        "none",       "disk",        "square",      "equal_area", "sample",  "upper_bound",
        "correction", "replacement", "peak",        "rate",       "count",   "history",
        "trace",      "usage",       "credibility", "trials",     "geometry"};
    const auto index = static_cast<std::size_t>(value);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief Name the extra storage a method uses in the published registry.
/// @param value Registered category.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view name(Workspace value) noexcept {
    constexpr std::array<std::string_view, 3> names{"none", "fixed_local", "dynamic"};
    const auto index = static_cast<std::size_t>(value);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief Name the comparison that applies to an output in the published registry.
/// @param value Registered category.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view name(Comparator value) noexcept {
    constexpr std::array<std::string_view, 5> names{"none", "numerical", "counts_and_limits",
                                                    "inequality", "decisions"};
    const auto index = static_cast<std::size_t>(value);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief Name the native call surface of a method in the published registry.
/// @param value Registered category.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view name(Adapter value) noexcept {
    constexpr std::array<std::string_view, 4> names{"reference", "plane", "ephemeris",
                                                    "specialized"};
    const auto index = static_cast<std::size_t>(value);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief What a method actually produced.
enum class Quantity {
    expected_inward_entries, ///< Expected inward entries over the window.
    plane_pc,                ///< Point estimate for the requested projected shape.
    upper_bound,             ///< Model-specific upper bound.
    unavailable,             ///< Method prevented before a quantity could be defined.
    sample_fraction,         ///< Fraction of trials satisfying the predicate.
    native_result, ///< Original adapter outcomes retain method-specific quantities and units.
};

/// @brief Data owned by a prepared study. Direct adapters also accept borrowed inputs.
enum class Source : std::uint8_t {
    plane,              ///< Fixed projected Gaussian.
    campaign,           ///< Supplied trajectories including realized maneuvers.
    local_encounter,    ///< Common-epoch orbital encounter.
    generated_ensemble, ///< Sampling plan and initial distribution.
    imported_evidence   ///< Archived trials with independently declared scope.
};

/// @brief Support of one output row. A visit and the entire time window are distinct.
enum class Domain : std::uint8_t {
    plane,       ///< Single supplied projection.
    visit,       ///< One local minimum in the supplied campaign.
    full_window, ///< Entire requested campaign window.
    native       ///< Support recorded by the specialized method.
};

/// @brief Meaning and multiplicity of a request for one study source.
struct Contract {
    Domain domain;     ///< Determines whether to allocate one row for each visit.
    Quantity quantity; ///< Physical meaning of the value, including unavailable requests.
    bool supported;    ///< The source supplies the data this method needs.

    /// @return True when the inventory requires one row for every retained visit.
    [[nodiscard]] constexpr bool local() const noexcept { return domain == Domain::visit; }
};

/// @brief Static entry for one name and revision.
struct Entry {
    Method method;                   ///< In-process identity.
    std::string_view name;           ///< Exact case-sensitive name.
    std::string_view revision;       ///< Full reference revision or native contract version.
    Family family;                   ///< Study category.
    Access access;                   ///< Availability and authorized target.
    Input input;                     ///< Required data for local execution.
    OptionKind options;              ///< Permitted settings.
    Output output;                   ///< Type of quantity provided.
    Workspace workspace;             ///< Extra work storage.
    Comparator comparator;           ///< Comparison applicable to this output.
    Adapter adapter{};               ///< Native dispatch contract.
    std::string_view provider{};     ///< Required compiled provider, or none.
    std::string_view domain{};       ///< Time support of the returned quantity.
    std::string_view assumptions{};  ///< Covariance and dependence requirements.
    std::string_view budget{};       ///< Relevant workload controls.
    std::string_view request_type{}; ///< Exact native request or adapter input type.
    std::string_view settings{};     ///< Method-specific controls and required options.
    std::array<std::string_view, 2> sources{}; ///< Accepted YAML sources. Empty for C++ only.
    std::string_view selector_revision{};      ///< Selector contract for a conditional trace.

    std::optional<Source> specialized_source{}; ///< Owned source for a specialized study adapter.

    /// @return True for a method this build can execute, false for a reference identity.
    [[nodiscard]] constexpr bool executable() const noexcept {
        return access != Access::unavailable;
    }

    /// @return True for a point estimate of disk mass on the supplied plane.
    [[nodiscard]] constexpr bool is_disk() const noexcept {
        return adapter == Adapter::plane && output == Output::disk;
    }

    /// @brief Determine the physical output and row scope before dispatch.
    /// @param source Owned study input.
    /// @return Expected result contract, including the scope of an unavailable attempt.
    [[nodiscard]] constexpr Contract contract(Source source) const noexcept {
        if (source == Source::plane || source == Source::campaign) {
            const bool campaign = source == Source::campaign;
            if (adapter == Adapter::plane) {
                const auto quantity = output == Output::sample        ? Quantity::sample_fraction
                                      : output == Output::upper_bound ? Quantity::upper_bound
                                                                      : Quantity::plane_pc;
                return {campaign ? Domain::visit : Domain::plane, quantity, true};
            }
            if (campaign && adapter == Adapter::ephemeris)
                return {Domain::full_window, Quantity::expected_inward_entries, true};
            return {campaign ? Domain::full_window : Domain::plane, Quantity::unavailable, false};
        }
        if (specialized_source == source) return {Domain::native, Quantity::native_result, true};
        return {Domain::native, Quantity::unavailable, false};
    }

    /// @brief Test a YAML source against this exact method contract.
    /// @param source Case-sensitive source name from the study input.
    /// @return True when the method can execute for that YAML source.
    [[nodiscard]] constexpr bool accepts(std::string_view source) const noexcept {
        return !source.empty() && (source == sources[0] || source == sources[1]);
    }
};

/// @brief Fault resolving a persistent method key.
enum class LookupError : std::uint8_t {
    unknown_method, ///< Name absent from the registry.
    wrong_revision  ///< Name recognized, exact revision unavailable.
};

/**
 * @brief List native methods and pinned reference identities.
 * @return Immutable entries with static lifetime in deterministic catalog order.
 */
[[nodiscard]] std::span<const Entry> registry() noexcept;

/// @brief List the methods this build can execute, in catalog order.
/// @return Lazy view over registry() with static lifetime.
[[nodiscard]] inline auto executable() noexcept {
    return registry() | std::views::filter(&Entry::executable);
}

/// @brief List the pinned reference identities that have no native implementation.
/// @return Lazy view over registry() with static lifetime.
[[nodiscard]] inline auto references() noexcept {
    return registry() | std::views::filter([](const Entry& e) { return !e.executable(); });
}

/// @brief List the methods that can run on one kind of study source.
/// @param source Owned study input.
/// @return Lazy view over registry() with static lifetime.
[[nodiscard]] inline auto supporting(Source source) noexcept {
    return registry() |
           std::views::filter([source](const Entry& e) { return e.contract(source).supported; });
}

/**
 * @brief Resolve an exact, case-sensitive name and revision.
 * @param name Full registered method name.
 * @param revision Full registered revision.
 * @return Identity, including unsupported entries, or a typed lookup error.
 */
[[nodiscard]] std::expected<Method, LookupError> find(std::string_view name,
                                                      std::string_view revision) noexcept;

/**
 * @brief Obtain the registry metadata of an in-process method.
 * @param method Method identity to inspect.
 * @return Pointer with static lifetime, or null for an unknown identity.
 */
[[nodiscard]] const Entry* describe(Method method) noexcept;

/// @brief Foster settings shared by the three explicitly named regions.
struct FosterSettings {
    pc::ZeroMiss zero_miss{pc::FosterOptions{}.zero_miss};              ///< Axes at zero miss.
    unsigned max_refinements{pc::FosterOptions{}.max_refinements};      ///< Maximum mesh halvings.
    double relative_tolerance{pc::FosterOptions{}.relative_tolerance};  ///< Relative agreement.
    double minimum_variance_m2{};                                       ///< Explicit floor in m².
    pc::CovariancePolicy covariance_policy{pc::CovariancePolicy::cara}; ///< Foster clipping policy.

    /// @brief Bind the caller's settings to the registered shape.
    /// @param region Region fixed by the requested method.
    /// @return Options for the native Foster kernel.
    [[nodiscard]] constexpr pc::FosterOptions native(pc::FosterRegion region) const noexcept {
        return {
            region,           zero_miss, max_refinements, relative_tolerance, minimum_variance_m2,
            covariance_policy};
    }
};

/// @brief One predeclared, single-shard Gaussian disk sample.
struct SampleSettings {
    std::uint64_t seed{};   ///< Philox key.
    std::uint64_t trials{}; ///< Fixed sample size up to sampling::max_shard_trials.
    double confidence{};    ///< Confidence for each one-sided limit.

    /// @return True for a valid confidence level and a nonempty, bounded shard.
    [[nodiscard]] constexpr bool valid() const noexcept {
        return trials > 0 && trials <= sampling::max_shard_trials && confidence > 0. &&
               confidence < 1.;
    }
};

/// @brief Empty settings select method defaults where the method permits them.
using Options = std::variant<std::monostate, FosterSettings, SampleSettings, pc::ElrodOptions,
                             pc::PrincipalOptions>;

/// @brief A single requested method with its own settings.
struct Request {
    Method method{Method::unknown}; ///< In-process method and revision.
    Options options{};              ///< Settings specific to the requested method.

    /// @return Explicit covariance floor in m², or positive zero for the selected policy.
    [[nodiscard]] double minimum_variance_m2() const noexcept {
        return std::visit(
            [](const auto& o) {
                if constexpr (requires { o.minimum_variance_m2; })
                    if (o.minimum_variance_m2 != 0.) return o.minimum_variance_m2;
                return 0.;
            },
            options);
    }
};

/// @brief Check plane compatibility and numerical controls before planning a study.
/// @param request Exact method and requested settings, including optional defaults.
/// @return True for a supported shape and valid options. Total trial budgets apply separately.
[[nodiscard]] bool valid_plane_request(const Request& request) noexcept;

/// @brief Ground study workload limits declared before execution.
struct Budget {
    std::size_t max_requests{}; ///< Maximum total request count, including unsupported entries.
    std::uint64_t max_trials{}; ///< Maximum completed trials across all requests.
};

/// @brief Rejection of an entire study before writing any rows.
enum class PlanError : std::uint8_t {
    empty_plan,          ///< No method requests.
    request_budget,      ///< More requests than authorized.
    insufficient_storage ///< Too few output rows.
};

/// @brief Row-level reason that a native implementation was not called.
enum class Error : std::uint8_t {
    unwritten,      ///< No row written yet.
    unknown_method, ///< Method absent from the registry.
    unsupported,    ///< Reference method unavailable for execution.
    wrong_options,  ///< Missing or incompatible option type.
    trial_budget,   ///< Requested trial count exceeds the remaining study allowance.
    wrong_input,    ///< The method requires a separate typed study interface.
};

/// @brief Completed sample and two separate one-sided confidence limits.
struct Sample {
    sampling::Counts counts; ///< Fixed trial count and observed hits.
    double fraction;         ///< Hits divided by trials.
    sampling::Limits limits; ///< Binomial limits at the requested marginal confidence.
};

/// @brief Retained counts when computing confidence limits failed.
struct LimitFailure {
    sampling::Error cause;   ///< Confidence calculation fault.
    sampling::Counts counts; ///< Completed trial count and observed hits.
};

/// @brief Successful estimates retain each method's complete native diagnostics.
using Value = std::variant<pc::Estimate, pc::FosterEstimate, Sample, scaling::Bound,
                           pc::ElrodEstimate, pc::PrincipalEstimate>;
/// @brief Failures retain their native domains and any completed sampling work.
using Failure =
    std::variant<Error, pc::Error, pc::FosterError, sampling::Error, LimitFailure, scaling::Error>;
/// @brief One complete native estimate or an explicit rejection or failure.
using Outcome = std::expected<Value, Failure>;

/// @brief One response in the original request order.
struct Record {
    Request request{}; ///< Exact request, including failed or denied settings.
    Outcome outcome{std::unexpected(Error::unwritten)}; ///< Result and diagnostics or typed fault.

    /// @brief Retrieve the projected variance decision for a successful named plane method.
    /// @return Borrowed audit while this record is unchanged, or null for other outcomes.
    [[nodiscard]] const pc::CovarianceAudit* covariance_audit() const noexcept {
        if (!outcome) return nullptr;
        if (const auto* p = std::get_if<pc::PrincipalEstimate>(&*outcome))
            return &p->covariance.audit;
        if (const auto* f = std::get_if<pc::FosterEstimate>(&*outcome)) return &f->audit;
        if (const auto* e = std::get_if<pc::ElrodEstimate>(&*outcome)) return &e->audit;
        return nullptr;
    }
};

/// @brief Work and coverage for one ordered comparison.
struct Summary {
    std::size_t used{};      ///< Number of records written, including failures.
    std::size_t attempted{}; ///< Number of requests that reached a native method.
    std::size_t succeeded{}; ///< Number of complete successful outcomes.
    std::uint64_t trials{};  ///< Trials completed, including any with failed limits.
};

/**
 * @brief Execute all requests in caller order on the same projected Gaussian.
 * @param plane Mean in meters and symmetric covariance in square meters.
 * @param radius_m Combined hard-body radius in meters.
 * @param requests Methods to compare, including any intentional repetitions.
 * @param budget Request and trial limits across this comparison.
 * @param output Caller-owned storage for at least one row per request.
 * @return Complete summary or a plan fault with the output untouched.
 * @note Every admitted request yields one record. No method is adopted automatically.
 */
[[nodiscard]] std::expected<Summary, PlanError> evaluate(pc::Plane plane, double radius_m,
                                                         std::span<const Request> requests,
                                                         Budget budget,
                                                         std::span<Record> output) noexcept;

} // namespace conjkit::methods
