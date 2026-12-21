/**
 * @file methods.cpp
 * @brief Resolve executable method identities and dispatch an ordered comparison.
 * @author Watson
 */
#include <conjkit/methods.hpp>
#include <conjkit/errors.hpp>
#include <conjkit/sequence.hpp>

#include <array>

namespace conjkit::methods {
namespace {

/// @brief Register a local projected method.
/// @param method In-process native identity.
/// @param name Stable name for persistence.
/// @param options Permitted request settings.
/// @param output Quantity returned by this method.
/// @return Dispatch contract for the native study revision.
constexpr Entry plane(Method method, std::string_view name, OptionKind options,
                      Output output) noexcept {
    return {method, name, native_revision, options, output, Adapter::plane};
}

/// @brief Call surface of a method outside the ordered plane comparison.
struct Binding {
    Adapter adapter{Adapter::specialized}; ///< Typed adapter or supplied tracks.
    std::string_view provider{"none"};     ///< Named provider for a callback.
    std::optional<Source> source{};        ///< Corresponding specialized study source, if any.
};

/// @brief Register a method with its own typed request.
/// @param method In-process identity.
/// @param name Stable name for persistence.
/// @param output Quantity returned.
/// @param binding Call surface, provider and owned source.
/// @return Dispatch contract for a typed C++ call.
constexpr Entry typed(Method method, std::string_view name, Output output,
                      Binding binding = {}) noexcept {
    Entry e{method, name, native_revision, OptionKind::specialized, output, binding.adapter};
    e.provider = binding.provider;
    e.specialized_source = binding.source;
    return e;
}

/// @brief Immutable list of executable methods in published order.
constexpr std::array catalog{
    plane(Method::disk, "conjkit.pc.disk", OptionKind::none, Output::disk),
    plane(Method::principal_circle, "conjkit.pc.principal_circle", OptionKind::principal,
          Output::disk),
    plane(Method::elrod, "conjkit.pc.elrod", OptionKind::elrod, Output::disk),
    plane(Method::principal_equal_area_square, "conjkit.pc.principal_equal_area_square",
          OptionKind::none, Output::equal_area),
    plane(Method::principal_square, "conjkit.pc.principal_square", OptionKind::none,
          Output::square),
    plane(Method::foster_circle, "conjkit.pc.foster.circle", OptionKind::foster, Output::disk),
    plane(Method::foster_square, "conjkit.pc.foster.square", OptionKind::foster, Output::square),
    plane(Method::foster_equal_area_square, "conjkit.pc.foster.equal_area_square",
          OptionKind::foster, Output::equal_area),
    plane(Method::sample_disk, "conjkit.sampling.disk", OptionKind::sampling, Output::sample),
    plane(Method::global_bound, "conjkit.scaling.global_bound", OptionKind::none,
          Output::upper_bound),
    typed(Method::uncertainty_correlate, "conjkit.uncertainty.correlate", Output::correction),
    typed(Method::uncertainty_frisbee, "conjkit.uncertainty.frisbee", Output::replacement),
    typed(Method::uncertainty_maximum, "conjkit.uncertainty.maximum", Output::peak),
    typed(Method::rates_instantaneous, "conjkit.rates.instantaneous", Output::rate),
    typed(Method::rates_hall_2d, "conjkit.rates.hall_2d", Output::count),
    typed(Method::rates_integrate, "conjkit.rates.integrate", Output::history,
          {.provider = "ballistic"}),
    typed(Method::ephemeris_pc_evaluate, "conjkit.ephemeris_pc.evaluate", Output::history,
          {.adapter = Adapter::ephemeris}),
    typed(Method::sequence_run, "conjkit.sequence.run", Output::trace, {.provider = "disk"}),
    typed(Method::sequence_applicability, "conjkit.sequence.applicability", Output::usage),
    typed(Method::credibility_disk, "conjkit.credibility.disk", Output::credibility),
    typed(Method::credibility_sphere, "conjkit.credibility.sphere", Output::credibility),
    typed(Method::credibility_maximum, "conjkit.credibility.maximum", Output::credibility),
    typed(Method::orbital_sampling_sample, "conjkit.orbital_sampling.sample", Output::trials,
          {.source = Source::generated_ensemble}),
    typed(Method::bfmc_read, "conjkit.bfmc.read", Output::trials,
          {.source = Source::imported_evidence}),
    typed(Method::hall_assess, "conjkit.hall.assess", Output::usage,
          {.source = Source::local_encounter}),
    typed(Method::hall_two, "conjkit.hall.two_dimensional", Output::count,
          {.source = Source::local_encounter}),
    typed(Method::hall_three, "conjkit.hall.three_dimensional", Output::history,
          {.source = Source::local_encounter}),
    typed(Method::sdmc_run, "conjkit.sdmc.run", Output::sample,
          {.source = Source::generated_ensemble}),
    typed(Method::simulation_run, "conjkit.simulation.run", Output::sample,
          {.source = Source::generated_ensemble}),
    typed(Method::multistep_run, "conjkit.multistep.run", Output::trace,
          {.source = Source::local_encounter}),
    typed(Method::uncertainty_dcp, "conjkit.uncertainty.dcp", Output::correction),
    typed(Method::uncertainty_dilution, "conjkit.uncertainty.dilution", Output::peak),
    typed(Method::credibility_peak, "conjkit.credibility.peak", Output::credibility,
          {.provider = "ballistic"}),
    typed(Method::diagnostics_circle, "conjkit.diagnostics.circle", Output::geometry)};

/// @brief Derive capabilities from the same contracts used for preflight and dispatch.
constexpr auto entries = [] {
    auto result = catalog;
    for (auto& entry : result) {
        if (entry.output == Output::trace) entry.selector_revision = sequence::revision;
        if (entry.contract(Source::plane).supported) entry.sources[0] = "encounter_plane";
        if (entry.contract(Source::campaign).supported)
            entry.sources[entry.sources[0].empty() ? 0 : 1] = "supplied_ephemerides";
    }
    return result;
}();

/// @brief Reject ambiguous keys and inconsistent dispatch contracts at compile time.
static_assert([] {
    for (const auto& entry : entries) {
        for (const auto& other : entries) {
            if (&other == &entry) break;
            if (entry.method == other.method || entry.name == other.name) return false;
        }
        if (entry.method == Method::unknown || entry.name.empty()) return false;
        if (entry.adapter == Adapter::plane && entry.output != Output::disk &&
            entry.output != Output::square && entry.output != Output::equal_area &&
            entry.output != Output::sample && entry.output != Output::upper_bound)
            return false;
        if (entry.adapter == Adapter::ephemeris && entry.output != Output::history) return false;
        if ((entry.adapter == Adapter::plane) == (entry.options == OptionKind::specialized))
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
    if (!shard) return error_of(shard);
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

/// @brief Expose the executable methods in declaration order.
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
