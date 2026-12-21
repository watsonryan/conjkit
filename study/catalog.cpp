/**
 * @file catalog.cpp
 * @brief Describe every executable method and list the pinned reference identities.
 * @author Watson
 */
#include <conjkit/catalog.hpp>

#include <array>

namespace conjkit::catalog {
namespace {
/// @brief Executable identity, abbreviated for the table below.
using M = methods::Method;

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
    }
    return {};
}

/// @brief Describe a local projected method with fixed work storage.
/// @param method In-process native identity.
/// @param family Study category.
/// @param comparator Applicable comparison type.
/// @return Description completed from the registered settings of the method.
constexpr Description plane(M method, Family family, Comparator comparator) noexcept {
    Description d{method,
                  family,
                  Input::plane_and_radius,
                  Workspace::fixed_local,
                  comparator,
                  "methods::Request",
                  {},
                  "local_plane",
                  assumptions(Input::plane_and_radius),
                  {}};
    return d;
}

/// @brief Method-specific request type, controls, support and work limits.
struct Binding {
    std::string_view request_type; ///< Compiled C++ argument type.
    std::string_view settings;     ///< Accepted controls.
    std::string_view domain;       ///< Support of the returned result.
    std::string_view budget;       ///< Limits on numerical work.
};

/// @brief Describe a method with its own typed request.
/// @param method In-process identity.
/// @param family Study category.
/// @param input Data contract.
/// @param workspace Storage required beyond the result.
/// @param comparator Applicable comparison.
/// @param binding Method-specific controls and support.
/// @return Complete description of a typed C++ call.
constexpr Description typed(M method, Family family, Input input, Workspace workspace,
                            Comparator comparator, Binding binding) noexcept {
    return {method,           family,         input,
            workspace,        comparator,     binding.request_type,
            binding.settings, binding.domain, assumptions(input),
            binding.budget};
}

/// @brief Descriptions in the order of methods::registry().
constexpr std::array table{
    plane(M::disk, Family::plane, Comparator::numerical),
    plane(M::principal_circle, Family::plane, Comparator::numerical),
    plane(M::elrod, Family::plane, Comparator::numerical),
    plane(M::principal_equal_area_square, Family::plane, Comparator::numerical),
    plane(M::principal_square, Family::plane, Comparator::numerical),
    plane(M::foster_circle, Family::plane, Comparator::numerical),
    plane(M::foster_square, Family::plane, Comparator::numerical),
    plane(M::foster_equal_area_square, Family::plane, Comparator::numerical),
    plane(M::sample_disk, Family::sampling, Comparator::counts_and_limits),
    plane(M::global_bound, Family::scaling, Comparator::inequality),
    typed(M::uncertainty_correlate, Family::correlation, Input::density_disk,
          Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Correlation",
           .settings = "limits, drivers and correlation",
           .domain = "common_epoch",
           .budget = "fixed"}),
    typed(M::uncertainty_frisbee, Family::scaling, Input::marginal_pair, Workspace::fixed_local,
          Comparator::numerical,
          {.request_type = "adapters::Marginals",
           .settings = "separate projected blocks and radius",
           .domain = "local_plane",
           .budget = "fixed"}),
    typed(M::uncertainty_maximum, Family::scaling, Input::marginal_pair, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::Maximum",
           .settings = "uncertainty::Search",
           .domain = "local_plane",
           .budget = "scale evaluations"}),
    typed(M::rates_instantaneous, Family::time_dependent, Input::gaussian, Workspace::fixed_local,
          Comparator::numerical,
          {.request_type = "adapters::Instantaneous",
           .settings = "rates::Surface",
           .domain = "instant",
           .budget = "angular order"}),
    typed(M::rates_hall_2d, Family::time_dependent, Input::arc, Workspace::fixed_local,
          Comparator::numerical,
          {.request_type = "adapters::Reduction",
           .settings = "rates::Surface and rates::Probability",
           .domain = "all_time",
           .budget = "angular order"}),
    typed(M::rates_integrate, Family::time_dependent, Input::flow, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::Integration",
           .settings = "window and rates::Options",
           .domain = "finite_window",
           .budget = "samples, nodes, refinements"}),
    typed(M::ephemeris_pc_evaluate, Family::ephemeris, Input::tracks, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "study::Campaign",
           .settings = "interval, covariance transport and rates integration controls",
           .domain = "finite_window",
           .budget = "intervals, samples, nodes"}),
    typed(M::sequence_run, Family::composite, Input::providers, Workspace::dynamic,
          Comparator::decisions,
          {.request_type = "adapters::Sequence",
           .settings = "sequence::Plan and stage inputs",
           .domain = "per_stage",
           .budget = "fixed"}),
    typed(M::sequence_applicability, Family::correlation, Input::diagnostics,
          Workspace::fixed_local, Comparator::numerical,
          {.request_type = "adapters::Applicability",
           .settings = "window, period, log factor and covariance warning",
           .domain = "encounter_window",
           .budget = "fixed"}),
    typed(M::credibility_disk, Family::credibility, Input::plane_study, Workspace::fixed_local,
          Comparator::numerical,
          {.request_type = "adapters::DiskScore",
           .settings = "maximum bisections",
           .domain = "local_plane",
           .budget = "iterations"}),
    typed(M::credibility_sphere, Family::credibility, Input::gaussian, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::SphereScore",
           .settings = "credibility::Options",
           .domain = "instant",
           .budget = "cells"}),
    typed(M::credibility_maximum, Family::credibility, Input::samples, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::Scores",
           .settings = "time samples and credibility::Options",
           .domain = "time_grid",
           .budget = "time samples, cells"}),
    typed(M::orbital_sampling_sample, Family::sampling, Input::orbits, Workspace::fixed_local,
          Comparator::counts_and_limits,
          {.request_type = "adapters::Trials",
           .settings = "study, first trial index and count",
           .domain = "trial_window",
           .budget = "trials, intervals"}),
    typed(M::bfmc_read, Family::sampling, Input::product, Workspace::fixed_local,
          Comparator::counts_and_limits,
          {.request_type = "adapters::External",
           .settings = "trial bytes and pinned bfmc::Request",
           .domain = "trial_window",
           .budget = "bytes, trials"}),
    typed(M::hall_assess, Family::correlation, Input::encounter, Workspace::fixed_local,
          Comparator::numerical,
          {.request_type = "hall::Encounter",
           .settings = "joint state, radius and gravity",
           .domain = "common_epoch",
           .budget = "fixed"}),
    typed(M::hall_two, Family::time_dependent, Input::encounter, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::Hall",
           .settings = "hall::Options",
           .domain = "all_time",
           .budget = "orbit iterations, refinements"}),
    typed(M::hall_three, Family::time_dependent, Input::encounter, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::Hall",
           .settings = "hall::Options",
           .domain = "encounter_window",
           .budget = "orbit iterations, refinements"}),
    typed(M::sdmc_run, Family::sampling, Input::orbits, Workspace::dynamic,
          Comparator::counts_and_limits,
          {.request_type = "sdmc::Study",
           .settings = "sampling plan, seed and dynamics",
           .domain = "trial_window",
           .budget = "trials, intervals"}),
    typed(M::simulation_run, Family::sampling, Input::orbits, Workspace::dynamic,
          Comparator::counts_and_limits,
          {.request_type = "simulation::Study",
           .settings = "sampling and propagation controls",
           .domain = "trial_window",
           .budget = "trials, intervals"}),
    typed(M::multistep_run, Family::composite, Input::encounter, Workspace::dynamic,
          Comparator::decisions,
          {.request_type = "adapters::Selection",
           .settings = "multistep::Options including stage and sampling policy",
           .domain = "per_stage",
           .budget = "samples, refinements, trials"}),
    typed(M::uncertainty_dcp, Family::correlation, Input::density_disk, Workspace::fixed_local,
          Comparator::numerical,
          {.request_type = "adapters::Density",
           .settings = "full state drivers, limits and correlation",
           .domain = "common_epoch",
           .budget = "fixed"}),
    typed(M::uncertainty_dilution, Family::scaling, Input::marginal_pair, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::Dilution",
           .settings = "uncertainty::DilutionOptions",
           .domain = "local_plane",
           .budget = "scale evaluations"}),
    typed(M::credibility_peak, Family::credibility, Input::arc, Workspace::dynamic,
          Comparator::numerical,
          {.request_type = "adapters::Peak",
           .settings = "offsets and credibility::PeakOptions",
           .domain = "sampled_window",
           .budget = "time samples, cells"}),
    typed(M::diagnostics_circle, Family::plane, Input::encounter, Workspace::fixed_local,
          Comparator::numerical,
          {.request_type = "adapters::Circle",
           .settings = "dependence, encounter limits and pc::PrincipalOptions",
           .domain = "local_plane",
           .budget = "quadrature order"})};

/// @brief Settings and work controls of a plane method, from its registered option kind.
/// @param options Settings the method accepts.
/// @return Accepted settings followed by the relevant work control.
constexpr std::array<std::string_view, 2> plane_controls(methods::OptionKind options) noexcept {
    using enum methods::OptionKind;
    switch (options) {
    case principal:
        return {"optional positive mode, variance floor, adaptive fallback", "quadrature order"};
    case elrod:
        return {"optional order, maximum order, variance floor", "quadrature order"};
    case foster:
        return {"optional zero-miss policy, tolerances and refinement limit", "refinements"};
    case sampling:
        return {"required seed, trials and confidence", "trials"};
    case none:
        return {"none", "fixed"};
    case specialized:
        break;
    }
    return {};
}

/// @brief Names recorded for comparison, with no native implementation.
constexpr std::array pinned{Reference{"Pc2D_Foster", cara_revision, Family::plane},
                            Reference{"PcElrod", cara_revision, Family::plane},
                            Reference{"PcCircle", cara_revision, Family::plane},
                            Reference{"PcCircleWithConjData", cara_revision, Family::plane},
                            Reference{"Pc_CovXCorr", cara_revision, Family::correlation},
                            Reference{"UsageViolationPc2D", cara_revision, Family::correlation},
                            Reference{"Pc2D_Hall", cara_revision, Family::time_dependent},
                            Reference{"Pc3D_Hall", cara_revision, Family::time_dependent},
                            Reference{"PcMultiStep", cara_revision, Family::composite},
                            Reference{"PcMultiStepWithSDMC", cara_revision, Family::composite},
                            Reference{"PcMultiStepWithPlots", cara_revision, Family::composite},
                            Reference{"Pc_SDMC", cara_revision, Family::sampling},
                            Reference{"Pc_MC_Kep2body_parallel", cara_revision, Family::sampling},
                            Reference{"MC_Pc_limits", cara_revision, Family::sampling},
                            Reference{"FrisbeeMaxPc", cara_revision, Family::scaling},
                            Reference{"PcDilution", cara_revision, Family::scaling},
                            Reference{"DilutionMaxPc", cara_revision, Family::scaling},
                            Reference{"Uc2D_Credibility", cara_revision, Family::credibility},
                            Reference{"Uc3D_Credibility", cara_revision, Family::credibility},
                            Reference{"EphPc", cara_revision, Family::ephemeris},
                            Reference{"EphemerisPc", cara_revision, Family::ephemeris}};
} // namespace

std::string_view name(Family value) noexcept {
    using enum Family;
    switch (value) {
    case plane:
        return "plane";
    case correlation:
        return "correlation";
    case time_dependent:
        return "time_dependent";
    case composite:
        return "composite";
    case sampling:
        return "sampling";
    case scaling:
        return "scaling";
    case credibility:
        return "credibility";
    case ephemeris:
        return "ephemeris";
    }
    return "unknown";
}

std::string_view name(Input value) noexcept {
    using enum Input;
    switch (value) {
    case plane_and_radius:
        return "plane_and_radius";
    case density_disk:
        return "density_disk";
    case marginal_pair:
        return "marginal_pair";
    case gaussian:
        return "gaussian";
    case arc:
        return "arc";
    case flow:
        return "flow";
    case tracks:
        return "tracks";
    case providers:
        return "providers";
    case diagnostics:
        return "diagnostics";
    case plane_study:
        return "plane_study";
    case samples:
        return "samples";
    case orbits:
        return "orbits";
    case encounter:
        return "encounter";
    case product:
        return "product";
    }
    return "unknown";
}

std::string_view name(Workspace value) noexcept {
    switch (value) {
    case Workspace::fixed_local:
        return "fixed_local";
    case Workspace::dynamic:
        return "dynamic";
    }
    return "unknown";
}

std::string_view name(Comparator value) noexcept {
    using enum Comparator;
    switch (value) {
    case numerical:
        return "numerical";
    case counts_and_limits:
        return "counts_and_limits";
    case inequality:
        return "inequality";
    case decisions:
        return "decisions";
    }
    return "unknown";
}

std::string_view name(methods::OptionKind value) noexcept {
    using enum methods::OptionKind;
    switch (value) {
    case none:
        return "none";
    case principal:
        return "principal";
    case elrod:
        return "elrod";
    case foster:
        return "foster";
    case sampling:
        return "sampling";
    case specialized:
        return "specialized";
    }
    return "unknown";
}

std::string_view name(methods::Output value) noexcept {
    using enum methods::Output;
    switch (value) {
    case disk:
        return "disk";
    case square:
        return "square";
    case equal_area:
        return "equal_area";
    case sample:
        return "sample";
    case upper_bound:
        return "upper_bound";
    case correction:
        return "correction";
    case replacement:
        return "replacement";
    case peak:
        return "peak";
    case rate:
        return "rate";
    case count:
        return "count";
    case history:
        return "history";
    case trace:
        return "trace";
    case usage:
        return "usage";
    case credibility:
        return "credibility";
    case trials:
        return "trials";
    case geometry:
        return "geometry";
    }
    return "unknown";
}

std::string_view name(methods::Adapter value) noexcept {
    switch (value) {
    case methods::Adapter::plane:
        return "plane";
    case methods::Adapter::ephemeris:
        return "ephemeris";
    case methods::Adapter::specialized:
        return "specialized";
    }
    return "unknown";
}

/// @brief Complete each plane description once from the registered option kind.
std::span<const Description> descriptions() noexcept {
    static const auto complete = [] {
        auto result = table;
        for (auto& d : result) {
            if (d.input != Input::plane_and_radius) continue;
            const auto controls = plane_controls(methods::describe(d.method)->options);
            d.settings = controls[0];
            d.budget = controls[1];
        }
        return result;
    }();
    return complete;
}

const Description* description(methods::Method method) noexcept {
    for (const auto& d : descriptions())
        if (d.method == method) return &d;
    return nullptr;
}

std::span<const Reference> references() noexcept {
    return pinned;
}

/// @brief Require both parts of the persistent reference key to match exactly.
std::expected<const Reference*, methods::LookupError>
find_reference(std::string_view name, std::string_view revision) noexcept {
    auto reason = methods::LookupError::unknown_method;
    for (const auto& reference : pinned) {
        if (reference.name != name) continue;
        if (reference.revision == revision) return &reference;
        reason = methods::LookupError::wrong_revision;
    }
    return std::unexpected(reason);
}
} // namespace conjkit::catalog
