/**
 * @file methods.cpp
 * @brief Inspect ground study identities and dispatch an ordered comparison.
 * @author Watson
 */
#include <conjkit/methods.hpp>
#include <conjkit/sequence.hpp>

#include <array>

namespace conjkit::methods {
namespace {

/**
 * @brief Describe a local projected method with fixed work storage.
 * @param method In-process native identity.
 * @param name Stable name for persistence.
 * @param family Study category.
 * @param options Permitted request settings.
 * @param output Quantity returned by this method.
 * @param comparator Applicable comparison type.
 * @return Metadata for the native study revision.
 */
constexpr Entry native(Method method, std::string_view name, Family family, OptionKind options,
                       Output output, Comparator comparator) noexcept {
    Entry entry{method,
                name,
                native_revision,
                family,
                Access::ground_study,
                Input::plane_and_radius,
                options,
                output,
                Workspace::fixed_local,
                comparator};
    entry.domain = "local_plane";
    entry.request_type = "methods::Request";
    entry.provider = "none";
    switch (options) {
    case OptionKind::principal:
        entry.settings = "optional positive mode, variance floor, adaptive fallback";
        entry.budget = "quadrature order";
        break;
    case OptionKind::elrod:
        entry.settings = "optional order, maximum order, variance floor";
        entry.budget = "quadrature order";
        break;
    case OptionKind::foster:
        entry.settings = "optional zero-miss policy, tolerances and refinement limit";
        entry.budget = "refinements";
        break;
    case OptionKind::sampling:
        entry.settings = "required seed, trials and confidence";
        entry.budget = "trials";
        break;
    case OptionKind::none:
        entry.settings = "none";
        entry.budget = "fixed";
        break;
    default:
        break;
    }
    return entry;
}

/**
 * @brief Preserve a pinned reference identity without authorizing execution.
 * @param method In-process reference identity.
 * @param name Full name of the reference method.
 * @param family Reference category.
 * @return Unavailable entry with no local execution contract.
 */
constexpr Entry reference(Method method, std::string_view name, Family family) noexcept {
    return {method,
            name,
            cara_revision,
            family,
            Access::unavailable,
            Input::unavailable,
            OptionKind::unavailable,
            Output::none,
            Workspace::none,
            Comparator::none};
}

/// @brief Method-specific input, domain and work settings for a typed adapter.
struct Binding {
    std::string_view request_type;     ///< Compiled C++ argument type.
    std::string_view settings;         ///< Accepted controls.
    std::string_view domain;           ///< Support of the returned result.
    std::string_view budget;           ///< Limits on numerical work.
    std::string_view provider{"none"}; ///< Named provider for a callback.
    std::optional<Source> source{};    ///< Corresponding specialized study source, if any.
};

/// @brief Bind the input and output types to the numerical contract.
/// @param method In-process identity.
/// @param name Stable name for persistence.
/// @param family Study category.
/// @param input Data contract.
/// @param output Quantity returned.
/// @param workspace Storage required beyond the result.
/// @param comparator Applicable comparison.
/// @param binding Method-specific controls and support.
/// @return A native contract for a typed C++ call.
constexpr Entry typed(Method method, std::string_view name, Family family, Input input,
                      Output output, Workspace workspace, Comparator comparator,
                      Binding binding) noexcept {
    Entry e{method,
            name,
            native_revision,
            family,
            Access::ground_study,
            input,
            OptionKind::specialized,
            output,
            workspace,
            comparator};
    e.request_type = binding.request_type;
    e.settings = binding.settings;
    e.domain = binding.domain;
    e.budget = binding.budget;
    e.provider = binding.provider;
    e.specialized_source = binding.source;
    return e;
}

/// @brief Immutable catalog of local studies followed by reference identities.
constexpr std::array catalog{
    native(Method::disk, "conjkit.pc.disk", Family::plane, OptionKind::none, Output::disk,
           Comparator::numerical),
    native(Method::principal_circle, "conjkit.pc.principal_circle", Family::plane,
           OptionKind::principal, Output::disk, Comparator::numerical),
    native(Method::elrod, "conjkit.pc.elrod", Family::plane, OptionKind::elrod, Output::disk,
           Comparator::numerical),
    native(Method::principal_equal_area_square, "conjkit.pc.principal_equal_area_square",
           Family::plane, OptionKind::none, Output::equal_area, Comparator::numerical),
    native(Method::principal_square, "conjkit.pc.principal_square", Family::plane, OptionKind::none,
           Output::square, Comparator::numerical),
    native(Method::foster_circle, "conjkit.pc.foster.circle", Family::plane, OptionKind::foster,
           Output::disk, Comparator::numerical),
    native(Method::foster_square, "conjkit.pc.foster.square", Family::plane, OptionKind::foster,
           Output::square, Comparator::numerical),
    native(Method::foster_equal_area_square, "conjkit.pc.foster.equal_area_square", Family::plane,
           OptionKind::foster, Output::equal_area, Comparator::numerical),
    native(Method::sample_disk, "conjkit.sampling.disk", Family::sampling, OptionKind::sampling,
           Output::sample, Comparator::counts_and_limits),
    native(Method::global_bound, "conjkit.scaling.global_bound", Family::scaling, OptionKind::none,
           Output::upper_bound, Comparator::inequality),
    typed(Method::uncertainty_correlate, "conjkit.uncertainty.correlate", Family::correlation,
          Input::density_disk, Output::correction, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Correlation",
           .settings = "limits, drivers and correlation",
           .domain = "common_epoch",
           .budget = "fixed"}),
    typed(Method::uncertainty_frisbee, "conjkit.uncertainty.frisbee", Family::scaling,
          Input::marginal_pair, Output::replacement, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Marginals",
           .settings = "separate projected blocks and radius",
           .domain = "local_plane",
           .budget = "fixed"}),
    typed(Method::uncertainty_maximum, "conjkit.uncertainty.maximum", Family::scaling,
          Input::marginal_pair, Output::peak, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::Maximum",
           .settings = "uncertainty::Search",
           .domain = "local_plane",
           .budget = "scale evaluations"}),
    typed(Method::rates_instantaneous, "conjkit.rates.instantaneous", Family::time_dependent,
          Input::gaussian, Output::rate, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Instantaneous",
           .settings = "rates::Surface",
           .domain = "instant",
           .budget = "angular order"}),
    typed(Method::rates_hall_2d, "conjkit.rates.hall_2d", Family::time_dependent, Input::arc,
          Output::count, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Reduction",
           .settings = "rates::Surface and rates::Probability",
           .domain = "all_time",
           .budget = "angular order"}),
    typed(Method::rates_integrate, "conjkit.rates.integrate", Family::time_dependent, Input::flow,
          Output::history, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::Integration",
           .settings = "window and rates::Options",
           .domain = "finite_window",
           .budget = "samples, nodes, refinements",
           .provider = "ballistic"}),
    typed(Method::ephemeris_pc_evaluate, "conjkit.ephemeris_pc.evaluate", Family::ephemeris,
          Input::tracks, Output::history, Workspace::dynamic, Comparator::numerical,
          {.request_type = "study::Campaign",
           .settings = "interval, covariance transport and rates integration controls",
           .domain = "finite_window",
           .budget = "intervals, samples, nodes"}),
    typed(Method::sequence_run, "conjkit.sequence.run", Family::composite, Input::providers,
          Output::trace, Workspace::dynamic, Comparator::decisions,
          {.request_type = "adapters::Sequence",
           .settings = "sequence::Plan and stage inputs",
           .domain = "per_stage",
           .budget = "fixed",
           .provider = "disk"}),
    typed(Method::sequence_applicability, "conjkit.sequence.applicability", Family::correlation,
          Input::diagnostics, Output::usage, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Applicability",
           .settings = "window, period, log factor and covariance warning",
           .domain = "encounter_window",
           .budget = "fixed"}),
    typed(Method::credibility_disk, "conjkit.credibility.disk", Family::credibility,
          Input::plane_study, Output::credibility, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::DiskScore",
           .settings = "maximum bisections",
           .domain = "local_plane",
           .budget = "iterations"}),
    typed(Method::credibility_sphere, "conjkit.credibility.sphere", Family::credibility,
          Input::gaussian, Output::credibility, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::SphereScore",
           .settings = "credibility::Options",
           .domain = "instant",
           .budget = "cells"}),
    typed(Method::credibility_maximum, "conjkit.credibility.maximum", Family::credibility,
          Input::samples, Output::credibility, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::Scores",
           .settings = "time samples and credibility::Options",
           .domain = "time_grid",
           .budget = "time samples, cells"}),
    typed(Method::orbital_sampling_sample, "conjkit.orbital_sampling.sample", Family::sampling,
          Input::orbits, Output::trials, Workspace::fixed_local, Comparator::counts_and_limits,
          {.request_type = "adapters::Trials",
           .settings = "study, first trial index and count",
           .domain = "trial_window",
           .budget = "trials, intervals",
           .source = Source::generated_ensemble}),
    typed(Method::bfmc_read, "conjkit.bfmc.read", Family::sampling, Input::product, Output::trials,
          Workspace::fixed_local, Comparator::counts_and_limits,
          {.request_type = "adapters::External",
           .settings = "trial bytes and pinned bfmc::Request",
           .domain = "trial_window",
           .budget = "bytes, trials",
           .source = Source::imported_evidence}),
    typed(Method::hall_assess, "conjkit.hall.assess", Family::correlation, Input::encounter,
          Output::usage, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "hall::Encounter",
           .settings = "joint state, radius and gravity",
           .domain = "common_epoch",
           .budget = "fixed",
           .source = Source::local_encounter}),
    typed(Method::hall_two, "conjkit.hall.two_dimensional", Family::time_dependent,
          Input::encounter, Output::count, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::Hall",
           .settings = "hall::Options",
           .domain = "all_time",
           .budget = "orbit iterations, refinements",
           .source = Source::local_encounter}),
    typed(Method::hall_three, "conjkit.hall.three_dimensional", Family::time_dependent,
          Input::encounter, Output::history, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::Hall",
           .settings = "hall::Options",
           .domain = "encounter_window",
           .budget = "orbit iterations, refinements",
           .source = Source::local_encounter}),
    typed(Method::sdmc_run, "conjkit.sdmc.run", Family::sampling, Input::orbits, Output::sample,
          Workspace::dynamic, Comparator::counts_and_limits,
          {.request_type = "sdmc::Study",
           .settings = "sampling plan, seed and dynamics",
           .domain = "trial_window",
           .budget = "trials, intervals",
           .source = Source::generated_ensemble}),
    typed(Method::simulation_run, "conjkit.simulation.run", Family::sampling, Input::orbits,
          Output::sample, Workspace::dynamic, Comparator::counts_and_limits,
          {.request_type = "simulation::Study",
           .settings = "sampling and propagation controls",
           .domain = "trial_window",
           .budget = "trials, intervals",
           .source = Source::generated_ensemble}),
    typed(Method::multistep_run, "conjkit.multistep.run", Family::composite, Input::encounter,
          Output::trace, Workspace::dynamic, Comparator::decisions,
          {.request_type = "adapters::Selection",
           .settings = "multistep::Options including stage and sampling policy",
           .domain = "per_stage",
           .budget = "samples, refinements, trials",
           .source = Source::local_encounter}),
    typed(Method::uncertainty_dcp, "conjkit.uncertainty.dcp", Family::correlation,
          Input::density_disk, Output::correction, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Density",
           .settings = "full state drivers, limits and correlation",
           .domain = "common_epoch",
           .budget = "fixed"}),
    typed(Method::uncertainty_dilution, "conjkit.uncertainty.dilution", Family::scaling,
          Input::marginal_pair, Output::peak, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::Dilution",
           .settings = "uncertainty::DilutionOptions",
           .domain = "local_plane",
           .budget = "scale evaluations"}),
    typed(Method::credibility_peak, "conjkit.credibility.peak", Family::credibility, Input::arc,
          Output::credibility, Workspace::dynamic, Comparator::numerical,
          {.request_type = "adapters::Peak",
           .settings = "offsets and credibility::PeakOptions",
           .domain = "sampled_window",
           .budget = "time samples, cells",
           .provider = "ballistic"}),
    typed(Method::diagnostics_circle, "conjkit.diagnostics.circle", Family::plane, Input::encounter,
          Output::geometry, Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Circle",
           .settings = "dependence, encounter limits and pc::PrincipalOptions",
           .domain = "local_plane",
           .budget = "quadrature order"}),
    reference(Method::Pc2D_Foster, "Pc2D_Foster", Family::plane),
    reference(Method::PcElrod, "PcElrod", Family::plane),
    reference(Method::PcCircle, "PcCircle", Family::plane),
    reference(Method::PcCircleWithConjData, "PcCircleWithConjData", Family::plane),
    reference(Method::Pc_CovXCorr, "Pc_CovXCorr", Family::correlation),
    reference(Method::UsageViolationPc2D, "UsageViolationPc2D", Family::correlation),
    reference(Method::Pc2D_Hall, "Pc2D_Hall", Family::time_dependent),
    reference(Method::Pc3D_Hall, "Pc3D_Hall", Family::time_dependent),
    reference(Method::PcMultiStep, "PcMultiStep", Family::composite),
    reference(Method::PcMultiStepWithSDMC, "PcMultiStepWithSDMC", Family::composite),
    reference(Method::PcMultiStepWithPlots, "PcMultiStepWithPlots", Family::composite),
    reference(Method::Pc_SDMC, "Pc_SDMC", Family::sampling),
    reference(Method::Pc_MC_Kep2body_parallel, "Pc_MC_Kep2body_parallel", Family::sampling),
    reference(Method::MC_Pc_limits, "MC_Pc_limits", Family::sampling),
    reference(Method::FrisbeeMaxPc, "FrisbeeMaxPc", Family::scaling),
    reference(Method::PcDilution, "PcDilution", Family::scaling),
    reference(Method::DilutionMaxPc, "DilutionMaxPc", Family::scaling),
    reference(Method::Uc2D_Credibility, "Uc2D_Credibility", Family::credibility),
    reference(Method::Uc3D_Credibility, "Uc3D_Credibility", Family::credibility),
    reference(Method::EphPc, "EphPc", Family::ephemeris),
    reference(Method::EphemerisPc, "EphemerisPc", Family::ephemeris)};

/// @brief Derive shared scientific assumptions from the registered input type.
/// @param input Physical data supplied to the adapter.
/// @return Assumptions the caller must establish.
constexpr std::string_view assumptions(Input input) noexcept {
    using enum Input;
    switch (input) {
    case plane_and_radius:
    case plane_study:
        return "projected Gaussian covariance";
    case marginal_pair:
        return "independent marginal covariance blocks";
    case density_disk:
        return "density response and valid joint residual";
    case gaussian:
        return "joint Gaussian state";
    case flow:
        return "differentiable Gaussian flow";
    case arc:
        return "ballistic Gaussian errors";
    case samples:
        return "joint Gaussian states";
    case encounter:
        return "common epoch and validated dependence";
    case tracks:
        return "independent tracks with covariance support";
    case orbits:
        return "joint factor and fixed indexed trials";
    case product:
        return "authenticated fixed independent trials";
    case providers:
        return "common event and explicit stage applicability";
    case diagnostics:
        return "supplied period and correction model";
    case unavailable:
        return {};
    }
    return {};
}

/// @brief Derive capabilities from the same contracts used for preflight and dispatch.
constexpr auto entries = [] {
    auto result = catalog;
    for (auto& entry : result) {
        if (entry.access == Access::unavailable) continue;
        entry.adapter = entry.input == Input::plane_and_radius ? Adapter::plane
                        : entry.input == Input::tracks         ? Adapter::ephemeris
                                                               : Adapter::specialized;
        entry.assumptions = assumptions(entry.input);
        if (entry.output == Output::trace) entry.selector_revision = sequence::revision;
        if (entry.contract(Source::plane).supported) entry.sources[0] = "encounter_plane";
        if (entry.contract(Source::campaign).supported)
            entry.sources[entry.sources[0].empty() ? 0 : 1] = "supplied_ephemerides";
    }
    return result;
}();

/// @brief Reject ambiguous keys and incomplete executable contracts at compile time.
static_assert([] {
    for (const auto& entry : entries) {
        for (const auto& other : entries) {
            if (&other == &entry) break;
            if (entry.method == other.method || entry.name == other.name) return false;
        }
        if (entry.access == Access::unavailable) continue;
        if (entry.adapter == Adapter::plane && entry.output != Output::disk &&
            entry.output != Output::square && entry.output != Output::equal_area &&
            entry.output != Output::sample && entry.output != Output::upper_bound)
            return false;
        if (entry.adapter == Adapter::ephemeris && entry.output != Output::history) return false;
        if (entry.request_type.empty() || entry.settings.empty() || entry.domain.empty() ||
            entry.budget.empty() || entry.assumptions.empty() || entry.output == Output::none)
            return false;
    }
    return true;
}());

/// @brief Check the option alternative before entering a numerical kernel.
/// @param entry Registered shape and settings kind.
/// @param options User settings. Native calls report their own numerical errors.
/// @return True when the options address the requested plane method.
bool matches(const Entry& entry, const Options& options) noexcept {
    if (!entry.contract(Source::plane).supported) return false;
    if (std::holds_alternative<std::monostate>(options))
        return entry.options != OptionKind::sampling;
    if (const auto* p = std::get_if<pc::PrincipalOptions>(&options))
        return entry.options == OptionKind::principal &&
               p->mode >= pc::PrincipalOptions::min_disk_mode;
    if (std::holds_alternative<pc::ElrodOptions>(options))
        return entry.options == OptionKind::elrod;
    if (std::holds_alternative<FosterSettings>(options)) return entry.options == OptionKind::foster;
    return entry.options == OptionKind::sampling && std::holds_alternative<SampleSettings>(options);
}

/// @brief Resolve the registered integration region before validation or evaluation.
/// @param entry Native Foster request.
/// @return The collision region implied by the registered output.
pc::FosterRegion region(const Entry& entry) noexcept {
    return entry.output == Output::disk     ? pc::FosterRegion::circle
           : entry.output == Output::square ? pc::FosterRegion::square
                                            : pc::FosterRegion::equal_area_square;
}

/**
 * @brief Count all predeclared trials before computing their separate one-sided limits.
 * @param plane Shared projected Gaussian.
 * @param radius Combined radius in meters.
 * @param settings Stream key, sample size and confidence.
 * @param allowance Trials remaining in the plan.
 * @param[in,out] trials Total trials completed, including any with failed limits.
 * @return Complete fraction and endpoints, or a typed fault with any completed counts.
 */
Outcome sample(pc::Plane plane, double radius, SampleSettings settings, std::uint64_t allowance,
               std::uint64_t& trials) noexcept {
    if (settings.trials > allowance) return std::unexpected(Error::trial_budget);
    const auto shard =
        sampling::disk({plane, radius, settings.seed, settings.trials}, 0, settings.trials);
    if (!shard) return std::unexpected(shard.error());
    const sampling::Counts counts{shard->count, shard->hits};
    trials += counts.trials;
    const auto limits = sampling::clopper_pearson(counts, settings.confidence);
    if (!limits) return std::unexpected(LimitFailure{limits.error(), counts});
    return Sample{counts, static_cast<double>(counts.hits) / static_cast<double>(counts.trials),
                  *limits};
}

/**
 * @brief Validate settings and call exactly the requested native method.
 * @param plane Shared projected Gaussian.
 * @param radius Combined radius in meters.
 * @param request Method identity and settings.
 * @param max_trials Whole-plan trial ceiling.
 * @param[in,out] trials Total trials completed so far.
 * @return Native result, native error or reason the row was denied.
 */
Outcome run(pc::Plane plane, double radius, const Request& request, std::uint64_t max_trials,
            std::uint64_t& trials) noexcept {
    const auto* entry = describe(request.method);
    if (!entry) return std::unexpected(Error::unknown_method);
    if (entry->access != Access::ground_study) return std::unexpected(Error::unsupported);
    if (entry->adapter != Adapter::plane) return std::unexpected(Error::wrong_input);
    if (!matches(*entry, request.options)) return std::unexpected(Error::wrong_options);
    switch (request.method) {
    case Method::disk:
        return pc::disk(plane, radius);
    case Method::principal_circle: {
        const auto* settings = std::get_if<pc::PrincipalOptions>(&request.options);
        return pc::principal_circle(plane, radius, settings ? *settings : pc::PrincipalOptions{});
    }
    case Method::elrod: {
        const auto* settings = std::get_if<pc::ElrodOptions>(&request.options);
        return pc::elrod(plane, radius, settings ? *settings : pc::ElrodOptions{});
    }
    case Method::principal_equal_area_square:
        return pc::principal_equal_area_square(plane, radius);
    case Method::principal_square:
        return pc::principal_square(plane, radius);
    case Method::global_bound:
        return scaling::global_bound(plane, radius);
    case Method::sample_disk: {
        return sample(plane, radius, std::get<SampleSettings>(request.options), max_trials - trials,
                      trials);
    }
    case Method::foster_circle:
    case Method::foster_square:
    case Method::foster_equal_area_square: {
        const auto* settings = std::get_if<FosterSettings>(&request.options);
        const auto options = settings ? *settings : FosterSettings{};
        return pc::foster(plane, radius, options.native(region(*entry)));
    }
    default:
        return std::unexpected(Error::unsupported);
    }
}
} // namespace

/// @brief Expose the catalog in declaration order.
std::span<const Entry> registry() noexcept {
    return entries;
}

/// @brief Require both parts of the persistent method key to match exactly.
std::expected<Method, LookupError> find(std::string_view name, std::string_view revision) noexcept {
    auto reason = LookupError::unknown_method;
    for (const auto& entry : entries) {
        if (entry.name != name) continue;
        if (entry.revision == revision) return entry.method;
        reason = LookupError::wrong_revision;
    }
    return std::unexpected(reason);
}

/// @brief Reject unknown numeric identifiers without indexing outside the catalog.
const Entry* describe(Method method) noexcept {
    for (const auto& entry : entries)
        if (entry.method == method) return &entry;
    return nullptr;
}

/// @brief Check numerical settings without consuming the trial budget or running a kernel.
bool valid_plane_request(const Request& request) noexcept {
    const auto* entry = describe(request.method);
    const auto& options = request.options;
    if (!entry || !matches(*entry, options)) return false;
    if (const auto* p = std::get_if<SampleSettings>(&options)) return p->valid();
    if (const auto* p = std::get_if<pc::PrincipalOptions>(&options)) return p->valid();
    if (const auto* p = std::get_if<pc::ElrodOptions>(&options)) return p->valid();
    if (const auto* p = std::get_if<FosterSettings>(&options)) {
        const auto o = p->native(region(*entry));
        return pc::FosterOptions::valid_tolerance(o.relative_tolerance) && o.valid_mesh() &&
               pc::valid_policy(o.covariance_policy, o.minimum_variance_m2);
    }
    return true;
}

/// @brief Validate storage before any evaluation and retain failed rows in order.
std::expected<Summary, PlanError> evaluate(pc::Plane plane, double radius_m,
                                           std::span<const Request> requests, Budget budget,
                                           std::span<Record> output) noexcept {
    if (requests.empty()) return std::unexpected(PlanError::empty_plan);
    if (requests.size() > budget.max_requests) return std::unexpected(PlanError::request_budget);
    if (requests.size() > output.size()) return std::unexpected(PlanError::insufficient_storage);
    Summary summary{};
    for (const auto& request : requests) {
        auto& row = output[summary.used++];
        row = {request, run(plane, radius_m, request, budget.max_trials, summary.trials)};
        if (row.outcome) ++summary.succeeded;
        if (row.outcome || !std::holds_alternative<Error>(row.outcome.error())) ++summary.attempted;
    }
    return summary;
}
} // namespace conjkit::methods
