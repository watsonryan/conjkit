/**
 * @file operations.hpp
 * @brief Bind specialized native requests to owned sources and a single fixed work budget.
 * @author Watson
 */
#pragma once
#include <conjkit/study.hpp>

#include <algorithm>

namespace conjkit::study::detail {
/// @brief Keep the plane and supplied-trajectory dispatch paths independent of generated trials.
/// @param s Immutable request set.
/// @return True for an explicitly selected native source.
inline bool specialized(const StudySpec& s) noexcept {
    return !std::holds_alternative<Plane>(s.source) && !std::holds_alternative<Campaign>(s.source);
}

/// @brief Require exactly one identity: a registered method or a pinned reference.
/// @param m Request from the study.
/// @return True for an executable method alone, or for a catalog reference with no method.
inline bool identified(const Method& m) noexcept {
    if (!m.reference) return methods::describe(m.request.method) != nullptr;
    const auto pinned = catalog::references();
    return m.request.method == methods::Method::unknown &&
           std::ranges::any_of(pinned, [&](const auto& r) { return &r == m.reference; });
}

/// @brief Validate method compatibility without invoking an estimator or propagator.
/// @param s User-provided study with explicit operation and total trial cap.
/// @return Failure on ambiguous adoption, borrowed inputs, mismatched methods or excess work.
inline Result<void> check_source(const StudySpec& s) {
    using M = methods::Method;
    const auto* local = std::get_if<LocalEncounter>(&s.source);
    const auto* generated = std::get_if<GeneratedEnsemble>(&s.source);
    const auto* imported = std::get_if<ImportedEvidence>(&s.source);
    const auto source = local       ? methods::Source::local_encounter
                        : generated ? methods::Source::generated_ensemble
                                    : methods::Source::imported_evidence;
    const bool automatic = s.operation == Operation::automatic;
    if (automatic && (!local || s.methods.size() != 1 || !s.methods.front().required ||
                      s.methods.front().request.method != M::multistep_run))
        return std::unexpected(Error::wrong_input);
    if (local && (std::holds_alternative<multistep::External>(local->options.sampling) ||
                  (!automatic && !std::holds_alternative<std::monostate>(local->options.sampling))))
        return std::unexpected(Error::invalid_options);
    if (imported &&
        (imported->bytes.empty() || imported->bytes.size() > imported->request.max_bytes ||
         digest::sha256(imported->bytes) != imported->request.product))
        return std::unexpected(Error::invalid_input);
    std::uint64_t left = s.budget.max_trials;
    for (const auto& m : s.methods) {
        const auto method = m.request.method;
        if (!identified(m)) return std::unexpected(Error::invalid_input);
        if (m.reference) {
            if (m.required) return std::unexpected(Error::reference_only);
            continue;
        }
        auto* e = methods::describe(method);
        if (!std::holds_alternative<std::monostate>(m.request.options))
            return std::unexpected(Error::invalid_options);
        if (!e->contract(source).supported || (method == M::multistep_run) != automatic)
            return std::unexpected(Error::wrong_input);
        std::uint64_t trials = 0;
        if (local) {
            if (const auto* plan = std::get_if<multistep::Trials>(&local->options.sampling)) {
                trials = plan->trials;
                if (!trials) return std::unexpected(Error::invalid_options);
            }
        } else if (generated) {
            if (auto* shard = std::get_if<adapters::Trials>(&generated->plan)) {
                if (method != M::orbital_sampling_sample)
                    return std::unexpected(Error::wrong_input);
                if (shard->first >= shard->study.trials ||
                    shard->count > shard->study.trials - shard->first)
                    return std::unexpected(Error::invalid_options);
                trials = shard->count;
            } else if (auto* plan = std::get_if<sdmc::Study>(&generated->plan)) {
                if (method != M::sdmc_run) return std::unexpected(Error::wrong_input);
                trials = plan->ensemble.trials;
            } else {
                if (method != M::simulation_run) return std::unexpected(Error::wrong_input);
                trials = std::get<simulation::Study>(generated->plan).ensemble.trials;
            }
        } else if (imported) {
            trials = imported->request.scope.trials;
            if (trials > imported->request.max_trials)
                return std::unexpected(Error::invalid_options);
        }
        if ((!local && !trials) || trials > left) return std::unexpected(Error::invalid_options);
        left -= trials;
    }
    return {};
}

/// @brief Construct a synchronous adapter request backed only by the immutable prepared study.
/// @param s Original study and work limits.
/// @param e Exact native contract.
/// @param[out] row Complete typed result or numerical refusal.
/// @param[in,out] work Counters for actual calls. Reading trial evidence generates no trials.
/// @param hall_input Inertial encounter for a Hall comparison, otherwise null.
/// @return Disposition of the native call.
inline Status dispatch(const StudySpec& s, const methods::Entry& e, Row& row, Workspace& work,
                       const hall::Encounter* hall_input) {
    adapters::Input input;
    if (const auto* local = std::get_if<LocalEncounter>(&s.source)) {
        if (s.operation == Operation::automatic)
            input = adapters::Selection{local->study, local->options};
        else if (hall_input)
            input = adapters::Hall{*hall_input, local->options.orbit};
        else
            return Status::calculation_failure;
    } else if (const auto* generated = std::get_if<GeneratedEnsemble>(&s.source)) {
        std::visit([&](const auto& plan) { input = plan; }, generated->plan);
        ++work.generated_calls;
    } else {
        const auto& external = std::get<ImportedEvidence>(s.source);
        input = adapters::External{external.bytes, external.request};
        ++work.imported_calls;
    }
    ++work.specialized_calls;
    auto outcome = adapters::evaluate({e.name, e.revision, std::move(input), s.budget.max_trials});
    if (!outcome) return Status::calculation_failure;
    row.specialized = std::make_shared<const adapters::Outcome>(std::move(*outcome));
    return std::visit(
        [&](const auto& result) {
            if (!result) return Status::calculation_failure;
            using T = std::remove_cvref_t<decltype(*result)>;
            if constexpr (std::is_same_v<T, orbital_sampling::Shard>) work.trials += result->count;
            if constexpr (std::is_same_v<T, sdmc::Estimate>) work.trials += result->counts.trials;
            if constexpr (std::is_same_v<T, multistep::Result>) {
                if (result->sample) {
                    ++work.generated_calls;
                    if (*result->sample) work.trials += (**result->sample).counts.trials;
                }
            }
            return Status::computed;
        },
        *row.specialized);
}
} // namespace conjkit::study::detail
