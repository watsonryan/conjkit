/**
 * @file adapters.cpp
 * @brief Resolve specialized method contracts and preserve their native result types.
 * @author Watson
 */
#include <conjkit/adapters.hpp>
#include <conjkit/catalog.hpp>

namespace conjkit::adapters {
namespace {
/// @brief Convert a compiled local projection provider to the selector's outcome.
/// @param source Input plane, radius and applicability.
/// @return Native probability or a retained numerical failure.
sequence::Outcome<double> disk_provider(const Sequence& source) {
    const auto result = pc::disk(source.plane, HardBodyRadius{source.radius_m});
    if (result) return {result->probability, result->rounded_one};
    using enum pc::Error;
    using S = sequence::State;
    switch (result.error()) {
    case underflow:
        return S::underflow;
    case saturation:
        return S::saturation;
    case not_positive_definite:
    case ill_conditioned:
        return S::invalid_covariance;
    case no_convergence:
        return S::convergence;
    default:
        return S::unsupported;
    }
}
} // namespace

/// @brief Resolve the native revision and reject mismatched inputs before numerical work.
std::expected<Outcome, Error> evaluate(const Request& request) {
    const auto method = methods::find(request.name, request.revision);
    if (!method) {
        // A reference identity is recorded for comparison and never executed.
        const auto reference = catalog::find_reference(request.name, request.revision);
        if (reference) return std::unexpected(Error::reference_only);
        const bool unknown = method.error() == methods::LookupError::unknown_method &&
                             reference.error() == methods::LookupError::unknown_method;
        return std::unexpected(unknown ? Error::unknown_method : Error::wrong_revision);
    }
    const auto& entry = *methods::describe(*method);
    const auto* in = &request.input;
    using enum methods::Method;
    switch (*method) {
    case hall_assess:
        if (auto x = std::get_if<Hall>(in))
            return hall::assess(x->encounter, x->options.conditioning);
        if (auto x = std::get_if<hall::Encounter>(in)) return hall::assess(*x);
        break;
    case hall_two:
        if (auto x = std::get_if<Hall>(in)) return hall::two_dimensional(x->encounter, x->options);
        break;
    case hall_three:
        if (auto x = std::get_if<Hall>(in))
            return hall::three_dimensional(x->encounter, x->options);
        break;
    case multistep_run:
        if (auto x = std::get_if<Selection>(in)) {
            const auto& plan = x->options.sampling;
            const auto* local = std::get_if<multistep::Trials>(&plan);
            const auto* external = std::get_if<multistep::External>(&plan);
            if ((local && local->trials > request.max_trials) ||
                (external && external->request.scope.trials > request.max_trials))
                return std::unexpected(Error::trial_budget);
            return multistep::run(x->study, x->options);
        }
        break;
    case diagnostics_circle:
        if (auto x = std::get_if<Circle>(in))
            return diagnostics::circle(x->primary, x->secondary, x->dependence, x->limits,
                                       HardBodyRadius{x->radius_m}, x->options);
        break;
    case rates_instantaneous:
        if (auto x = std::get_if<Instantaneous>(in))
            return rates::instantaneous(x->state, HardBodyRadius{x->radius_m}, x->surface);
        break;
    case rates_hall_2d:
        if (auto x = std::get_if<Reduction>(in))
            return rates::hall_2d(x->arc, HardBodyRadius{x->radius_m}, x->surface, x->probability);
        break;
    case rates_integrate:
        if (auto x = std::get_if<Integration>(in)) {
            if (x->provider != entry.provider) return std::unexpected(Error::unknown_provider);
            return rates::integrate(x->arc, x->window, HardBodyRadius{x->radius_m}, x->options);
        }
        break;
    case sequence_run:
        if (auto x = std::get_if<Sequence>(in)) {
            if (x->provider != entry.provider) return std::unexpected(Error::unknown_provider);
            sequence::Engines engines;
            engines.plane = [x] { return disk_provider(*x); };
            return sequence::run(x->plan, engines);
        }
        break;
    case sequence_applicability:
        if (auto x = std::get_if<Applicability>(in))
            return sequence::applicability(x->window, x->period_s, x->log_factor, x->covariance);
        break;
    case orbital_sampling_sample:
        if (auto x = std::get_if<Trials>(in)) {
            if (x->count > request.max_trials) return std::unexpected(Error::trial_budget);
            return orbital_sampling::sample(x->study, x->first, x->count);
        }
        break;
    case sdmc_run:
        if (auto x = std::get_if<sdmc::Study>(in)) {
            if (x->ensemble.trials > request.max_trials)
                return std::unexpected(Error::trial_budget);
            return sdmc::run(*x);
        }
        break;
    case simulation_run:
        if (auto x = std::get_if<simulation::Study>(in)) {
            if (x->ensemble.trials > request.max_trials)
                return std::unexpected(Error::trial_budget);
            return simulation::run(*x);
        }
        break;
    case bfmc_read:
        if (auto x = std::get_if<External>(in)) {
            if (x->request.scope.trials > request.max_trials)
                return std::unexpected(Error::trial_budget);
            return bfmc::read(x->bytes, x->request);
        }
        break;
    case uncertainty_correlate:
        if (auto x = std::get_if<Correlation>(in))
            return uncertainty::correlate(x->primary, x->secondary, x->limits,
                                          HardBodyRadius{x->radius_m}, x->first, x->second, x->rho);
        break;
    case uncertainty_frisbee:
        if (auto x = std::get_if<Marginals>(in))
            return uncertainty::frisbee(x->pair, HardBodyRadius{x->radius_m});
        break;
    case uncertainty_maximum:
        if (auto x = std::get_if<Maximum>(in))
            return uncertainty::maximum(x->input.pair, HardBodyRadius{x->input.radius_m},
                                        x->options);
        break;
    case uncertainty_dcp:
        if (auto x = std::get_if<Density>(in))
            return uncertainty::dcp(x->primary, x->secondary, x->limits,
                                    HardBodyRadius{x->radius_m}, x->first, x->second, x->rho);
        break;
    case uncertainty_dilution:
        if (auto x = std::get_if<Dilution>(in))
            return uncertainty::dilution(x->input.pair, HardBodyRadius{x->input.radius_m},
                                         x->options);
        break;
    case credibility_disk:
        if (auto x = std::get_if<DiskScore>(in))
            return credibility::disk(x->plane, HardBodyRadius{x->radius_m}, x->iterations);
        break;
    case credibility_sphere:
        if (auto x = std::get_if<SphereScore>(in))
            return credibility::sphere(x->state, HardBodyRadius{x->radius_m}, x->options);
        break;
    case credibility_maximum:
        if (auto x = std::get_if<Scores>(in))
            return credibility::maximum(x->samples, HardBodyRadius{x->radius_m}, x->options);
        break;
    case credibility_peak:
        if (auto x = std::get_if<Peak>(in)) {
            if (x->provider != entry.provider) return std::unexpected(Error::unknown_provider);
            const auto path = [x](double t) -> std::expected<rates::Gaussian, credibility::Error> {
                auto state = rates::gaussian_at(x->arc, t);
                if (!state) return std::unexpected(credibility::Error::state_failure);
                return *state;
            };
            return credibility::peak(path, x->offsets_s, HardBodyRadius{x->radius_m}, x->options);
        }
        break;
    default:
        break;
    }
    return std::unexpected(Error::wrong_input);
}
} // namespace conjkit::adapters
