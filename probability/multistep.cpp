/**
 * @file multistep.cpp
 * @brief Execute a conditional study using shared covariance, dynamics and event identity.
 * @author Watson
 */
#include <conjkit/multistep.hpp>
#include "../core/state_covariance.hpp"
#include "../core/symmetric_eigen.hpp"
#include "../screening/encounter/encounter_density.hpp"
#include <cmath>
#include <algorithm>
#include <numeric>

namespace conjkit::multistep {
namespace {
/// @brief Check exact velocity zero patterns before attempting any higher-dimensional model.
/// @param c An object's covariance in its source axes.
/// @return Independent diagonal and cross-block quality flags.
VelocityQuality quality(const hall::Matrix6& c) noexcept {
    VelocityQuality q{true, true};
    for (unsigned i = 0; i < 3; ++i) {
        q.zero_diagonal &= c[i + 3][i + 3] == 0.;
        for (unsigned j = 0; j < 3; ++j)
            q.zero_cross &= c[i][j + 3] == 0.;
    }
    return q;
}

/// @brief Check a singular joint covariance before retaining a plane-only result.
/// @param e Common inertial inputs.
/// @param cross Cross-object covariance in the same coordinates.
/// @return True for a finite symmetric positive semidefinite distribution.
bool semidefinite(const hall::Encounter& e, const hall::Matrix6& cross) noexcept {
    sdmc::Matrix joint{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j) {
            joint[i][j] = e.primary_covariance[i][j];
            joint[i + 6][j + 6] = e.secondary_covariance[i][j];
            joint[i][j + 6] = joint[j + 6][i] = cross[i][j];
        }
    for (unsigned i = 0; i < joint.size(); ++i)
        if (joint[i][i] == 0. && std::ranges::any_of(joint[i], [](double x) { return x != 0.; }))
            return false;
    const auto spectrum = encounter::detail::symmetric_eigen(joint);
    return spectrum && spectrum->values.front() >= 0.;
}

/// @brief Rotate the position and velocity portions of an instantaneous RTN density response.
/// @param state Inertial state defining the object's axes.
/// @param driver Unscaled RTN response and fractional standard deviation.
/// @return Response in inertial axes or invalid input for an undefined frame.
std::expected<uncertainty::StateDriver, Error>
rotate_driver(const CartesianState& state, const uncertainty::StateDriver& driver) noexcept {
    const auto rotation = encounter::detail::rtn_rotation(state);
    if (!rotation) return std::unexpected(Error::invalid_study);
    auto result = driver;
    for (unsigned offset : {0u, 3u}) {
        const auto& v = driver.sensitivity;
        const encounter::detail::Row<3> original{v[offset], v[offset + 1], v[offset + 2]};
        for (unsigned j = 0; j < 3; ++j) {
            const auto x = encounter::detail::inner((*rotation)[j], original);
            if (!std::isfinite(x.hi)) return std::unexpected(Error::invalid_study);
            result.sensitivity[offset + j] = x.hi;
        }
    }
    return result;
}

/// @brief Select the position response without forming a rounded one-sigma displacement.
/// @param d Unscaled state sensitivity in the source axes.
/// @return Position contribution to the density model.
encounter::detail::Response position(const uncertainty::StateDriver& d) noexcept {
    return {d.sigma, {d.sensitivity[0], d.sensitivity[1], d.sensitivity[2]}};
}

/// @brief Extract a position block in the common inertial frame.
/// @param matrix Primary, secondary or cross covariance with position rows first.
/// @return The top-left three-by-three block.
Covariance3 position(const hall::Matrix6& matrix) {
    Covariance3 out{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            out[i][j] = matrix[i][j];
    return out;
}

/// @brief Require all Cartesian coordinates to be finite before accepting even a supplied prior.
/// @param state Common-epoch absolute state.
/// @return True for six finite components.
bool finite(const CartesianState& state) {
    for (double x : state.position_m)
        if (!std::isfinite(x)) return false;
    for (double x : state.velocity_mps)
        if (!std::isfinite(x)) return false;
    return true;
}

/// @brief Derive one object's inertial covariance from the RTN axes of its own state.
/// @param state Finite inertial state defining the instantaneous axes.
/// @param rtn Position then velocity covariance in those axes, in SI units.
/// @return Inertial covariance, or no value for undefined axes or an unusable matrix.
std::optional<hall::Matrix6> inertial(const CartesianState& state,
                                      const hall::Matrix6& rtn) noexcept {
    using namespace encounter::detail;
    const auto basis = frozen_rotation(state.position_m, state.velocity_mps, FrozenFrame::rsw);
    if (!basis) return {};
    // An explicit zero velocity row is a valid deterministic component in its source axes.
    const auto rotated = inertial_from_rtn(rtn, *basis, true);
    if (!rotated) return {};
    return *rotated;
}

/// @brief Select the physical time domain of a native trial ensemble.
/// @param t Fixed trial policy.
/// @param result Available analytical evidence.
/// @param plan Applicability cutoffs controlling enlargement to the full segment.
/// @return Explicit or derived window, empty when no suitable window was available.
std::optional<rates::Window> window(const Trials& t, const Result& result,
                                    const sequence::Plan& plan) {
    if (t.window) return t.window;
    // Expand the estimated interaction interval to cover the tails of the trial distribution.
    const auto expand = [](rates::Window w) {
        const double middle = std::midpoint(w.begin_s, w.end_s);
        const double half = std::max(90., 1.5 * (w.end_s - w.begin_s));
        return rates::Window{middle - half, middle + half};
    };
    if (result.integral && *result.integral) {
        const auto& v = **result.integral;
        const auto& cut = plan.integral_cut;
        const auto segment = v.segment;
        if (v.extended > cut.extended || v.offset > cut.offset || v.inaccurate > cut.inaccurate)
            return segment;
        auto w = expand(v.window);
        w.begin_s = std::max(w.begin_s, segment.begin_s);
        w.end_s = std::min(w.end_s, segment.end_s);
        return w;
    }
    if (result.reduction && *result.reduction) {
        const auto& v = **result.reduction;
        const auto& cut = plan.reduction_cut;
        if (v.extended > cut.extended || v.offset > cut.offset || v.inaccurate > cut.inaccurate)
            return {};
        return expand(v.window);
    }
    if (result.assessment) return expand(result.assessment->window);
    return {};
}

/// @brief Identify the reduction variant without conflating a count and a disk estimate.
/// @param method Applied analytical variant.
/// @return Corresponding adoption code.
sequence::Code code(hall::Method method) {
    if (method == hall::Method::reduced_full) return sequence::Code::reduced_full;
    if (method == hall::Method::reduced_plane) return sequence::Code::reduced_plane;
    return sequence::Code::reduced;
}

/// @brief Retain the cause of a failed orbital calculation in the common trace.
/// @param error Failure already stored with full native detail in Result.
/// @return Execution category used by the common selector.
sequence::State reason(hall::Error error) {
    using enum hall::Error;
    using S = sequence::State;
    switch (error) {
    case covariance:
        return S::invalid_covariance;
    case work_limit:
        return S::budget;
    case time:
    case angular:
    case overlap:
        return S::convergence;
    default:
        return S::unsupported;
    }
}
} // namespace

/// @brief Bind the selector to one verified twelve-dimensional input distribution.
std::expected<Result, Error> run(const Study& s, const Options& options) {
    using sequence::Indicators;
    // The supplied blocks stay in their source axes for the exact zero patterns and the
    // plane projection. Every other stage uses the inertial blocks held in e.
    const auto& source = s.encounter;
    auto e = s.encounter;
    const bool rtn = s.covariance_basis == encounter::Basis::rtn;
    if (!rtn && s.covariance_basis != encounter::Basis::inertial)
        return std::unexpected(Error::invalid_study);
    auto p = options.plan;
    const auto* trials = std::get_if<Trials>(&options.sampling);
    const auto* ext = std::get_if<External>(&options.sampling);
    if (trials && !p.sample_relative_target)
        p.sample_relative_target = trials->options.relative_target;
    if (!finite(e.primary) || !finite(e.secondary) ||
        !(e.radius_m > 0 && std::isfinite(e.radius_m)) ||
        !(e.mu_m3_s2 > 0 && std::isfinite(e.mu_m3_s2)) ||
        (s.frame != encounter::Frame::eme2000 && s.frame != encounter::Frame::gcrf))
        return std::unexpected(Error::invalid_study);
    if (rtn) {
        const auto first = inertial(e.primary, source.primary_covariance);
        const auto second = inertial(e.secondary, source.secondary_covariance);
        if (!first || !second) return std::unexpected(Error::invalid_study);
        e.primary_covariance = *first;
        e.secondary_covariance = *second;
    }
    if (options.velocity_check < VelocityCheck::none ||
        options.velocity_check > VelocityCheck::diagonal_and_cross ||
        !pc::valid_policy(options.covariance_policy) || p.usage || p.upper || p.log_correction ||
        options.orbit.full_window || (options.orbit.window && p.full_window.value_or(false)) ||
        (p.sample != sequence::Mode::prevent && !trials && !ext) || (trials && trials->trials == 0))
        return std::unexpected(Error::invalid_options);
    if (options.diagnostic_samples &&
        (!*options.diagnostic_samples || *options.diagnostic_samples > 1'000'000 ||
         p.integral == sequence::Mode::prevent))
        return std::unexpected(Error::invalid_options);
    if (options.orbit.window) p.full_window = false;
    if (ext && (!options.identity || ext->request.scope.primary != options.identity->primary ||
                ext->request.scope.secondary != options.identity->secondary ||
                ext->request.scope.event != options.identity->event ||
                ext->request.scope.manifest != options.identity->manifest ||
                ext->request.scenario != options.identity->scenario ||
                ext->request.primary_revision != options.identity->inputs.primary_revision ||
                ext->request.secondary_revision != options.identity->inputs.secondary_revision ||
                ext->request.scope.tca != s.epoch ||
                static_cast<double>(ext->request.scope.radius_um) / 1e6 != e.radius_m))
        return std::unexpected(Error::external_scope);
    Result r{};
    r.velocity_quality = {quality(source.primary_covariance), quality(source.secondary_covariance)};
    r.quality_stop = std::ranges::any_of(r.velocity_quality, [&](const VelocityQuality& q) {
        return (options.velocity_check >= VelocityCheck::diagonal && q.zero_diagonal) ||
               (options.velocity_check == VelocityCheck::diagonal_and_cross && q.zero_cross);
    });
    auto limits = options.limits;
    limits.allow_semidefinite = options.covariance_policy == pc::CovariancePolicy::cara;
    auto plane = e, reduction = e, integral = e;
    auto trial_cross = e.cross_covariance;
    if (options.density) {
        const auto& d = *options.density;
        if (e.cross_covariance != hall::Matrix6{} ||
            (!d.plane && !d.reduction && !d.integral && !d.sampling))
            return std::unexpected(Error::invalid_options);
        auto first = d.primary, second = d.secondary;
        if (d.basis == encounter::Basis::rtn) {
            const auto a = rotate_driver(e.primary, first), b = rotate_driver(e.secondary, second);
            if (!a || !b) return std::unexpected(Error::invalid_study);
            first = *a;
            second = *b;
        } else if (d.basis != encounter::Basis::inertial)
            return std::unexpected(Error::invalid_options);
        auto cross = uncertainty::cross_covariance(e.primary_covariance, e.secondary_covariance,
                                                   first, second, d.correlation);
        if (!cross) return std::unexpected(Error::covariance);
        r.density_cross = *cross;
        if (d.plane) plane.cross_covariance = *cross;
        if (d.reduction) reduction.cross_covariance = *cross;
        if (d.integral) integral.cross_covariance = *cross;
        if (d.sampling) trial_cross = *cross;
    }
    auto factor = sdmc::joint_factor(e.primary_covariance, e.secondary_covariance, trial_cross);
    const auto* dynamics = trials ? std::get_if<sdmc::Dynamics>(&trials->dynamics) : nullptr;
    const bool independent_kepler =
        options.covariance_policy == pc::CovariancePolicy::cara &&
        p.sample != sequence::Mode::prevent && trial_cross == hall::Matrix6{} && dynamics &&
        trials->orbital_elements &&
        (*dynamics == sdmc::Dynamics::two_body || *dynamics == sdmc::Dynamics::alternate);
    // Independent RTN blocks were validated before rotation. A zero velocity row can
    // rotate into a null mode with no zero diagonal entries.
    if (!factor && r.quality_stop) {
        if ((!rtn || trial_cross != hall::Matrix6{}) && !semidefinite(e, trial_cross))
            return std::unexpected(Error::covariance);
    } else if (!factor && !independent_kepler)
        return std::unexpected(Error::covariance);
    encounter::Object a{e.primary, s.epoch, s.frame, encounter::Basis::inertial,
                        position(e.primary_covariance)};
    encounter::Object b{e.secondary, s.epoch, s.frame, encounter::Basis::inertial,
                        position(e.secondary_covariance)};
    if (rtn) {
        a.basis = b.basis = encounter::Basis::rtn;
        a.covariance_m2 = position(source.primary_covariance);
        b.covariance_m2 = position(source.secondary_covariance);
    }
    if (options.density && options.density->plane) {
        const auto& d = *options.density;
        r.geometry = encounter::detail::prepare_density(
            a, b, limits, position(d.primary), position(d.secondary), d.correlation, d.basis);
    } else {
        r.geometry = encounter::prepare(
            a, b, encounter::CrossCovariance{position(plane.cross_covariance)}, limits);
    }
    if (!r.geometry && r.geometry.error() == encounter::Error::invalid_limits)
        return std::unexpected(Error::invalid_options);
    if (r.quality_stop)
        r.assessment = std::unexpected(hall::Error::covariance);
    else
        r.assessment = hall::assess(plane, options.covariance_policy);
    if (r.assessment && r.geometry) {
        const auto& d = *r.assessment;
        p.usage = Indicators{d.extended, d.offset, d.inaccurate, false};
        p.upper = d.upper;
        p.log_correction = d.log_correction;
    }
    const auto domain = [&](sequence::Code code, sequence::Provider provider,
                            sequence::Support support, sequence::Predicate predicate,
                            sequence::Quantity quantity, double offset = 0.) {
        sequence::Domain d{};
        if (options.identity) {
            const auto& id = *options.identity;
            d.run = id.manifest;
            d.event = id.event;
            d.scenario = id.scenario;
            d.model = id.model;
            d.identity = id.inputs;
            d.identity.primary = id.primary;
            d.identity.secondary = id.secondary;
        }
        d.origin = s.epoch;
        d.offset_s = offset;
        d.method = code;
        d.support = support;
        d.predicate = predicate;
        d.quantity = quantity;
        d.identity.radius_m = e.radius_m;
        d.identity.provider = provider;
        return d;
    };
    const auto finite_domain = [&](sequence::Domain d, rates::Window window) {
        const sequence::Interval piece{s.epoch, window.begin_s, window.end_s};
        d.pieces.push_back(piece);
        if (const auto bracket = sequence::covering(piece)) {
            d.begin = bracket->earliest();
            d.end = bracket->latest();
        } else {
            d.support = sequence::Support::unknown;
        }
        return sequence::EvaluatedDomain{std::move(d)};
    };
    if (r.geometry && (!p.first || p.recompute)) {
        p.plane_domain = sequence::EvaluatedDomain{domain(
            sequence::Code::plane, sequence::Provider::encounter, sequence::Support::plane,
            sequence::Predicate::plane, sequence::Quantity::probability, r.geometry->offset_s)};
    }
    sequence::Engines engines;
    engines.independent_sample = ext != nullptr;
    engines.invalid_velocity_covariance = r.quality_stop;
    engines.plane = [&]() -> sequence::Outcome<double> {
        using S = sequence::State;
        if (!r.geometry)
            return r.geometry.error() == encounter::Error::bad_covariance ? S::invalid_covariance
                                                                          : S::unsupported;
        const auto estimate =
            pc::principal_circle(r.geometry->plane, e.radius_m,
                                 {.mode = 1, .covariance_policy = options.covariance_policy});
        if (estimate) {
            r.covariance = estimate->covariance.audit;
            r.plane = estimate->estimate;
        } else
            r.plane = std::unexpected(estimate.error());
        if (!*r.plane) {
            using enum pc::Error;
            switch (r.plane->error()) {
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
        return {(**r.plane).probability, (**r.plane).rounded_one};
    };
    engines.reduction = [&]() -> sequence::Outcome<sequence::Reduction> {
        auto controls = options.orbit;
        controls.conditioning = options.covariance_policy;
        controls.window.reset();
        r.reduction = hall::two_dimensional(reduction, controls);
        if (!*r.reduction) return reason(r.reduction->error());
        const auto& v = **r.reduction;
        return sequence::Reduction{
            v.evidence,
            {v.extended, v.offset, v.inaccurate, false},
            code(v.method),
            v.plane_alternative,
            sequence::EvaluatedDomain{
                domain(code(v.method), sequence::Provider::kepler,
                       v.method == hall::Method::reduced_plane ? sequence::Support::plane
                                                               : sequence::Support::all_time,
                       sequence::Predicate::entry, sequence::Quantity::entries, v.peak_time_s)}};
    };
    engines.integral = [&](bool full) -> sequence::Outcome<sequence::Integral> {
        auto controls = options.orbit;
        controls.conditioning = options.covariance_policy;
        controls.full_window = full;
        controls.use_plane = false;
        r.integral =
            hall::three_dimensional_observed(integral, controls, r.integral_work.emplace());
        if (!*r.integral) return reason(r.integral->error());
        const auto& v = **r.integral;
        const auto method = v.method == hall::Method::extended ? sequence::Code::extended
                                                               : sequence::Code::integrated;
        auto scope = domain(method, sequence::Provider::kepler, sequence::Support::interval,
                            sequence::Predicate::entry, sequence::Quantity::entries);
        return sequence::Integral{v.evidence,
                                  {v.extended, v.offset, v.inaccurate, false},
                                  finite_domain(scope, v.window)};
    };
    engines.sample = [&]() -> sequence::Outcome<sequence::Sample> {
        if (ext) {
            r.product = bfmc::read(ext->bytes, ext->request);
            if (!*r.product) return sequence::State::rejected;
            return (**r.product).sample;
        }
        const auto& t = *trials;
        auto settings = t.options;
        settings.relative_target = *p.sample_relative_target;
        const auto w = (!t.window && options.orbit.window) ? options.orbit.window : window(t, r, p);
        if (!w) {
            r.sample = std::unexpected(sdmc::Failure{sdmc::Error::invalid_input, {}});
            return sequence::State::unsupported;
        }
        r.sample_window = orbital_sampling::Window{e.mu_m3_s2, w->begin_s, w->end_s,
                                                   e.radius_m, 0.,         t.max_intervals};
        if (!factor && !independent_kepler) {
            r.sample = std::unexpected(sdmc::Failure{sdmc::Error::covariance, {}});
            return sequence::State::invalid_covariance;
        }
        const orbital_sampling::Study ensemble{{e.primary, e.secondary},
                                               independent_kepler ? sdmc::Matrix{} : *factor,
                                               *r.sample_window,
                                               t.seed,
                                               t.trials,
                                               t.confidence};
        if (const auto* d = std::get_if<sdmc::Dynamics>(&t.dynamics)) {
            sdmc::Study study{ensemble, *d, settings};
            if (t.orbital_elements &&
                (*d == sdmc::Dynamics::two_body || *d == sdmc::Dynamics::alternate)) {
                auto elements =
                    independent_kepler
                        ? sdmc::prepare_kepler(
                              study, {e.primary_covariance, e.secondary_covariance},
                              r.sampling_covariance.emplace(), options.covariance_policy)
                        : sdmc::equinoctial(study);
                if (!elements) {
                    r.sample = std::unexpected(sdmc::Failure{elements.error(), {}});
                    return elements.error() == sdmc::Error::no_convergence
                               ? sequence::State::convergence
                           : elements.error() == sdmc::Error::covariance
                               ? sequence::State::invalid_covariance
                               : sequence::State::unsupported;
                }
                study = *elements;
                r.sampled_elements = true;
            }
            r.sample = sdmc::run(study);
        } else {
            const auto& controls = std::get<Numerical>(t.dynamics);
            r.sample = simulation::run({ensemble, controls.model, controls.integrator, settings});
        }
        if (!*r.sample) {
            auto c = std::get_if<sdmc::Error>(&r.sample->error().cause);
            if (c && *c == sdmc::Error::work_limit) return sequence::State::budget;
            if (c && *c == sdmc::Error::no_convergence) return sequence::State::convergence;
            if (c && *c == sdmc::Error::covariance) return sequence::State::invalid_covariance;
            return sequence::State::rejected;
        }
        auto scope = domain(sequence::Code::sample, sequence::Provider::simulation,
                            sequence::Support::interval, sequence::Predicate::overlap,
                            sequence::Quantity::frequency);
        scope.design = sequence::Design{t.trials, t.confidence, t.seed};
        return sequence::Sample{(**r.sample).counts, t.confidence, {}, finite_domain(scope, *w)};
    };
    auto trace = sequence::run(p, engines);
    if (!trace)
        return std::unexpected(trace.error() == sequence::Error::invalid_plan
                                   ? Error::invalid_options
                                   : Error::invalid_result);
    r.trace = *trace;
    // Reuse the prepared distribution once the selector has finished. A requested
    // diagnostic cannot re-run a stage or change the adopted value or its reasons.
    if (!r.quality_stop && options.diagnostic_samples && !trace->integral_attempted && r.geometry &&
        trace->plane_state != sequence::State::invalid_covariance &&
        trace->reduction_state != sequence::State::invalid_covariance &&
        trace->integral_state != sequence::State::invalid_covariance) {
        auto controls = options.orbit;
        controls.conditioning = options.covariance_policy;
        controls.full_window = p.full_window.value_or(false);
        controls.use_plane = false;
        controls.max_samples = *options.diagnostic_samples;
        r.diagnostic =
            hall::three_dimensional_observed(integral, controls, r.diagnostic_work.emplace());
    }
    return r;
}

std::expected<uncertainty::StateDriver, Error> density_driver(const io::CdmObject& object,
                                                              encounter::Basis basis) noexcept {
    if (basis != encounter::Basis::rtn && basis != encounter::Basis::inertial)
        return std::unexpected(Error::invalid_options);
    if (!object.density || (object.frame != io::Frame::gcrf && object.frame != io::Frame::eme2000))
        return std::unexpected(Error::invalid_study);
    const auto& d = *object.density;
    if (!(d.uncertainty >= 0.) || !std::isfinite(d.uncertainty) ||
        !finite({d.position_m, d.velocity_m_s}))
        return std::unexpected(Error::invalid_study);
    uncertainty::StateDriver driver{};
    driver.sigma = d.uncertainty;
    for (unsigned j = 0; j < 3; ++j) {
        driver.sensitivity[j] = d.position_m[j];
        driver.sensitivity[j + 3] = d.velocity_m_s[j];
    }
    if (basis == encounter::Basis::inertial)
        return rotate_driver({object.state.position_m, object.state.velocity_m_s}, driver);
    return driver;
}

std::expected<Density, Error> density_from_cdm(const io::Cdm& message,
                                               encounter::Basis basis) noexcept {
    if (message.objects[0].frame != message.objects[1].frame)
        return std::unexpected(Error::invalid_study);
    const auto first = density_driver(message.objects[0], basis);
    const auto second = density_driver(message.objects[1], basis);
    if (!first || !second) return std::unexpected(!first ? first.error() : second.error());
    Density result{*first, *second};
    result.basis = basis;
    return result;
}

/// @brief Bind a decoded message to a study that keeps each covariance in its RTN axes.
std::expected<Result, Error>
run(const io::Cdm& message, const io::OffsetTable& table,
    const std::variant<encounter::Independent, hall::Matrix6>& dependence, const Options& options) {
    const auto epoch = io::resolve(message.tca, table);
    if (!epoch || !message.hbr_m) return std::unexpected(Error::invalid_study);
    const auto& [a, b] = message.objects;
    if ((a.frame != io::Frame::eme2000 && a.frame != io::Frame::gcrf) || a.frame != b.frame ||
        !a.covariance_si || !b.covariance_si)
        return std::unexpected(Error::invalid_study);
    Study s{};
    s.epoch = *epoch;
    s.frame = a.frame == io::Frame::eme2000 ? encounter::Frame::eme2000 : encounter::Frame::gcrf;
    s.covariance_basis = encounter::Basis::rtn;
    auto& e = s.encounter;
    e.primary = {a.state.position_m, a.state.velocity_m_s};
    e.secondary = {b.state.position_m, b.state.velocity_m_s};
    e.primary_covariance = *a.covariance_si;
    e.secondary_covariance = *b.covariance_si;
    if (const auto* x = std::get_if<hall::Matrix6>(&dependence)) e.cross_covariance = *x;
    e.radius_m = *message.hbr_m;
    return run(s, options);
}
} // namespace conjkit::multistep
