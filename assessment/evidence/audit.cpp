/**
 * @file audit.cpp
 * @brief Resolve association cardinality before counting missed actions and review gaps.
 * @author Watson
 */
#include <conjkit/audit.hpp>
#include <algorithm>
#include <map>
#include <set>

namespace conjkit::audit {
namespace {
/// @brief Test role-sensitive event identifiers.
/// @param e Event to validate.
/// @return True when both distinct object IDs and the event ID are nonzero.
bool valid(const Event& e) {
    return e.id && e.primary && e.secondary && e.primary != e.secondary;
}
/// @brief Test closed-window proximity without signed subtraction overflow.
/// @param a Reference TCA interval.
/// @param b Observed TCA interval.
/// @param limit Largest allowable gap.
/// @return True when the two intervals intersect or lie within the specified gap.
bool near(TcaWindow a, TcaWindow b, std::uint64_t limit) {
    if (a.earliest() > b.earliest()) std::swap(a, b);
    return a.latest() >= b.earliest() ||
           std::uint64_t(b.earliest().tai_ns) - std::uint64_t(a.latest().tai_ns) <= limit;
}
} // namespace
std::optional<double> Report::recall() const noexcept {
    if (!expected) return {};
    return double(matched) / double(expected);
}
std::optional<double> Report::precision() const noexcept {
    if (!observed) return {};
    return double(matched) / double(observed);
}
bool Report::complete() const noexcept {
    if (strict && (unassessed || unmapped || invalid_attempts || extra || !wide_ids.empty()))
        return false;
    return expected && expected == matched && !missed && !splits && !merged && !unresolved &&
           !false_clearances && !lost_emergency && !missed_escalations && !late &&
           !uncertain_time && !unverified_responses && !unnecessary_escalations;
}
namespace {
/// @brief Compute nonnegative elapsed nanoseconds without signed overflow.
/// @param a Earlier or later instant.
/// @param b Other endpoint.
/// @return Absolute elapsed time including the full representable range.
std::uint64_t distance(Instant a, Instant b) noexcept {
    if (a < b) std::swap(a, b);
    return std::uint64_t(a.tai_ns) - std::uint64_t(b.tai_ns);
}
/// @brief Match a provider notification independently of subsequent lifecycle updates.
/// @param truth Required cause.
/// @param actual Recorded cause.
/// @return True for the same delivered revision.
bool linked(const std::optional<Trigger>& truth, const std::optional<Trigger>& actual) {
    if (!truth || !actual) return false;
    return truth->provider == actual->provider && truth->id == actual->id &&
           truth->version == actual->version && truth->received == actual->received &&
           truth->created == actual->created && !truth->canceled && !actual->canceled;
}
/// @brief Discover all associations before scoring timing and action quality.
/// @param reference Reference information boundary.
/// @param labels Independently labeled events.
/// @param candidate Candidate information boundary.
/// @param observations Recorded events at that boundary.
/// @param rules Timing and identity limits.
/// @param strict Require the independent mapping and all coverage checks.
/// @return Evidence graph and counts or inconsistent inputs.
std::expected<Report, Error> match_events(Cutoff reference, std::span<const Label> labels,
                                          Cutoff candidate,
                                          std::span<const Observation> observations, Rules rules,
                                          bool strict) {
    const auto tolerance_ns = rules.gap_ns;
    if (!rules.bin_ns) return std::unexpected(Error::invalid_limit);
    if (reference.at != candidate.at || reference.population != candidate.population ||
        reference.population == digest::Hash{})
        return std::unexpected(Error::different_cutoff);
    Report out;
    out.expected = labels.size();
    out.observed = observations.size();
    out.strict = strict;
    out.unassessed = rules.unassessed;
    std::map<std::uint64_t, std::uint64_t> mapping;
    std::set<std::uint64_t> mapped, planning;
    for (auto link : rules.mapping)
        if (!link.reference || !link.candidate ||
            !mapping.emplace(link.reference, link.candidate).second ||
            !mapped.insert(link.candidate).second)
            return std::unexpected(Error::identity);
    std::map<std::uint64_t, Work> workload;
    auto bin = [&](Instant at) -> Work& {
        auto id = (std::uint64_t(at.tai_ns) ^ (std::uint64_t(1) << 63)) / rules.bin_ns;
        return workload.try_emplace(id, Work{id}).first->second;
    };
    std::map<std::uint64_t, const Label*> truth;
    std::map<std::uint64_t, const Observation*> observed;
    std::map<std::pair<std::uint64_t, std::uint64_t>, std::vector<const Observation*>> pairs;
    const auto valid_trigger = [&](const std::optional<Trigger>& t) {
        return !t || (t->id && t->version && t->received <= reference.at &&
                      (!t->created || *t->created <= t->received) &&
                      (!strict || (t->provider && t->created)));
    };
    for (const auto& l : labels) {
        if (!valid_trigger(l.trigger)) return std::unexpected(Error::invalid);
        if (!valid(l.event) || !truth.emplace(l.event.id, &l).second)
            return std::unexpected(Error::identity);
    }
    for (const auto& o : observations) {
        if (!valid_trigger(o.trigger)) return std::unexpected(Error::invalid);
        auto& effort = bin(o.event.time.earliest());
        ++effort.events;
        effort.plans += o.priority == assessment::Priority::plan;
        if (o.acted) ++bin(*o.acted).actions;
        for (auto& attempt : o.retries) {
            if (attempt.at > candidate.at || !valid_trigger(attempt.trigger))
                return std::unexpected(Error::invalid);
            ++bin(attempt.at).actions;
        }
        if (!valid(o.event) || !observed.emplace(o.event.id, &o).second)
            return std::unexpected(Error::identity);
        if ((o.acted && *o.acted > candidate.at) || o.priority < assessment::Priority::monitor ||
            o.priority > assessment::Priority::plan)
            return std::unexpected(Error::invalid);
    }
    for (const auto& [id, o] : observed)
        pairs[{o->event.primary, o->event.secondary}].push_back(o);
    std::map<std::uint64_t, std::size_t> degree;
    std::map<std::uint64_t, std::vector<const Observation*>> possible;
    for (const auto& [id, l] : truth) {
        for (const auto* o : pairs[{l->event.primary, l->event.secondary}]) {
            if (!near(l->event.time, o->event.time, tolerance_ns)) continue;
            out.links.push_back({id, o->event.id});
            possible[id].push_back(o);
            ++degree[o->event.id];
            if (l->plan) planning.insert(o->event.id);
        }
    }
    for (const auto& [id, o] : observed) {
        if (!degree[id]) out.extra_ids.push_back(id);
        if (!planning.contains(id) && o->priority == assessment::Priority::plan)
            out.extra_plan_ids.push_back(id);
        if (distance(o->event.time.earliest(), o->event.time.latest()) > rules.width_ns)
            out.wide_ids.push_back(id);
        out.merged += degree[id] > 1;
        out.unresolved += o->unresolved;
        out.false_clearances +=
            o->cleared && (degree[id] != 0 || o->unresolved || o->retained_emergency);
    }
    for (const auto& [id, l] : truth) {
        const auto& matches = possible[id];
        if (matches.empty()) out.missing_ids.push_back(id);
        out.splits += matches.size() > 1;
        const bool one = matches.size() == 1 && degree[matches.front()->event.id] == 1;
        const Observation* o = one ? matches.front() : nullptr;
        if (o) {
            auto time = o->event.time;
            auto error = std::max(distance(l->event.time.earliest(), time.earliest()),
                                  distance(l->event.time.latest(), time.latest()));
            out.worst_endpoint_ns = std::max(out.worst_endpoint_ns, error);
            bool accurate = error <= rules.endpoint_ns &&
                            distance(time.earliest(), time.latest()) <= rules.width_ns;
            bool identified = !strict || (mapping.contains(id) && mapping.at(id) == o->event.id);
            out.uncertain_time += !accurate;
            out.unmapped += !identified;
            if (!identified || !accurate) o = nullptr;
        }
        out.matched += o != nullptr;
        if (l->emergency &&
            (!o || !o->retained_emergency || (strict && !linked(l->trigger, o->trigger))))
            out.lost_emergency_ids.push_back(id);
        if (l->plan && (!o || o->priority != assessment::Priority::plan))
            out.missed_plan_ids.push_back(id);
        if (!l->deadline) continue;
        bool credited = false;
        auto attempt = [&](Instant at, const std::optional<Trigger>& trigger) {
            bool active = linked(l->trigger, trigger) && at >= l->trigger->received &&
                          (!l->trigger->inactive_since || at < *l->trigger->inactive_since) &&
                          (!trigger->inactive_since || at < *trigger->inactive_since);
            bool timely = active && at < *l->deadline;
            out.responses.push_back({id, at, active, timely});
            out.invalid_attempts += !timely;
            credited |= timely;
        };
        if (o) {
            if (o->acted) attempt(*o->acted, o->trigger);
            for (auto& action : o->retries)
                attempt(action.at, action.trigger);
        }
        out.unverified_responses += !credited;
        out.pending += !credited && reference.at < *l->deadline;
        out.late += !credited && reference.at >= *l->deadline;
    }
    for (const auto& [id, work] : workload)
        out.workload.push_back(work);
    out.unnecessary_escalations = out.extra_plan_ids.size();
    out.missed_escalations = out.missed_plan_ids.size();
    out.lost_emergency = out.lost_emergency_ids.size();
    out.extra = out.extra_ids.size();
    out.missed = out.missing_ids.size();
    return out;
}
} // namespace
std::expected<Report, Error> compare(Cutoff reference, std::span<const Label> labels,
                                     Cutoff candidate, std::span<const Observation> observations,
                                     std::uint64_t tolerance_ns,
                                     std::optional<std::uint64_t> endpoint_ns) {
    return match_events(reference, labels, candidate, observations,
                        Rules{tolerance_ns, UINT64_MAX, endpoint_ns.value_or(tolerance_ns)}, false);
}
std::expected<Report, Error> verify(Cutoff reference, std::span<const Label> labels,
                                    Cutoff candidate, std::span<const Observation> observations,
                                    Rules rules) {
    return match_events(reference, labels, candidate, observations, rules, true);
}
bool Findings::ready_for_review() const noexcept {
    return assessed && !workflow_pending && !missing && !stale && !invalidated && !unresolved &&
           !geometry && !new_risk && !unreconciled && !excess_risk;
}
std::expected<Findings, Error> review(Review p, std::span<const std::uint64_t> required,
                                      std::span<const Variant> cases) {
    if (!(p.limit > 0 && p.limit <= 1)) return std::unexpected(Error::invalid_limit);
    if (p.run == digest::Hash{} || required.empty()) return std::unexpected(Error::identity);
    std::set<std::uint64_t> pending(required.begin(), required.end());
    if (pending.contains(0) || pending.size() != required.size())
        return std::unexpected(Error::identity);
    std::map<std::uint64_t, const evidence::Scope*> scopes;
    for (const auto& scope : p.scopes)
        if (scope.run != p.run || !pending.contains(scope.scenario) ||
            scope.predicate != evidence::Predicate::overlap ||
            !scopes.emplace(scope.scenario, &scope).second)
            return std::unexpected(Error::identity);
    Findings out;
    out.workflow_pending =
        !(p.coordinated && p.acknowledged && p.analyst_reviewed && p.independent_check);
    for (const auto& v : cases) {
        if (!pending.erase(v.id)) return std::unexpected(Error::identity);
        if (v.post_pc_upper && !(*v.post_pc_upper >= 0 && *v.post_pc_upper <= 1))
            return std::unexpected(Error::invalid);
        ++out.assessed;
        out.stale += p.now >= v.valid_until;
        out.invalidated += p.run != v.run;
        const auto scope = scopes.find(v.id);
        const auto supported = scope != scopes.end() && v.support
                                   ? evidence::post(*scope->second, *v.support, p.limit, p.now)
                                   : Match::unknown;
        out.unresolved += !v.complete || supported == Match::unknown;
        out.geometry += !v.robust_geometry;
        out.new_risk += !v.no_adverse_secondary;
        out.unreconciled += !v.reconstructed;
        out.excess_risk +=
            supported == Match::no || (v.post_pc_upper && *v.post_pc_upper > p.limit);
    }
    out.missing = pending.size();
    return out;
}
} // namespace conjkit::audit
