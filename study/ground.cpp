/**
 * @file ground.cpp
 * @brief Combine geometric coverage with local selection, independent evidence and strict audit.
 * @author Watson
 */
#include <conjkit/ground.hpp>
#include <conjkit/errors.hpp>
#include <conjkit/io/multistep.hpp>
#include "core/numerics/vec3.hpp"
#include "screening/fleet/orbital_inventory.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>

namespace conjkit::ground {
digest::Hash radius_digest(double radius_m, const digest::Hash& volume_profile) {
    if (!std::isfinite(radius_m) || radius_m <= 0 || volume_profile == digest::Hash{}) return {};
    orbital_fleet::detail::Writer out("conjkit.ground.radius.v1");
    out.number(radius_m);
    out.append(volume_profile);
    return out.state.finish();
}
digest::Hash offset_digest(io::OffsetTable table) {
    orbital_fleet::detail::Writer out("conjkit.utc.v1");
    out.word(table.changes.size());
    for (const auto& change : table.changes) {
        out.word(std::chrono::sys_days{change.effective}.time_since_epoch().count());
        out.word(change.tai_minus_utc.count());
    }
    out.word(std::chrono::sys_days{table.end}.time_since_epoch().count());
    return out.state.finish();
}
digest::Hash screening_digest(const orbital_fleet::Plan& plan) {
    const auto index = orbital_fleet::detail::inventory(plan);
    return index ? index->snapshot : digest::Hash{};
}
/// @brief Immutable identities shared by all evidence requests of one campaign.
struct Prepared::Index {
    /// @brief One primary revision per scenario, including nominal.
    struct Primary {
        std::uint64_t revision; ///< Trajectory revision.
        digest::Hash ledger;    ///< Full trajectory identity.
    };
    /// @brief Secondary versions stay fixed across all candidate comparisons.
    struct Secondary {
        std::uint64_t id;       ///< Stable object ID.
        std::uint64_t revision; ///< Frozen source revision.
    };
    digest::Hash run{};        ///< Full manifest.
    digest::Hash population{}; ///< Independent catalog identity.
    digest::Hash model{};      ///< Selected CDM, scenarios, policy and numerical settings.
    digest::Hash producer{};   ///< Expected provenance of independent enclosures.
    std::map<std::uint64_t, Duty> duties;       ///< Actual secondary to event mapping.
    std::map<std::uint64_t, Secondary> events;  ///< Event to frozen secondary.
    std::map<std::uint64_t, Primary> scenarios; ///< Scenario to frozen primary.
    std::uint64_t primary{};                    ///< Protected object ID.
    Instant available{};                        ///< Latest receipt among the inputs for the bound.
    Instant begin{};                            ///< First requested TAI instant.
    Instant end{};                              ///< Last requested TAI instant.
    double radius_m{};        ///< Combined spherical hard body of the selected encounter.
    PreparationStats stats{}; ///< Logical manifest and receipt traffic.
};
namespace {
using Binding = Prepared::Index; ///< Shared immutable scope metadata.
/// @brief Require exactly one whole-catalog input of a given family.
/// @param run Frozen manifest.
/// @param kind Required input family.
/// @return The declared artifact or an invalid digest.
digest::Hash artifact(const manifest::Run& run, manifest::Kind kind) {
    digest::Hash hash{};
    for (const auto& x : run.inputs)
        if (x.kind == kind && !x.subject) {
            if (hash != digest::Hash{}) return {};
            hash = x.hash;
        }
    return hash;
}
/// @brief Preserve original receipt, routing and expiration data in canonical archive order.
/// @param[out] out Writer for the model digest.
/// @param d One delivery within the cutoff.
void encode_delivery(orbital_fleet::detail::Writer& out, const Delivery& d) {
    const auto time = [&](std::optional<Instant> t) {
        out.word(t.has_value());
        if (t) out.word(t->tai_ns);
    };
    const auto profile = [&](ReportingProfile p) {
        out.word(p.revision);
        out.word(p.service);
        out.word(p.source);
    };
    out.word(d.archive);
    out.word(d.provider);
    out.append(digest::sha256(d.kvn));
    const auto& rec = d.receipt.record;
    out.word(rec.message_id);
    out.word(rec.revision);
    out.word(rec.primary);
    out.word(rec.secondary);
    out.word(rec.cdm_received);
    out.word(rec.can_received);
    out.word(rec.canceled);
    time(rec.created_at);
    time(rec.received_at);
    time(d.valid_until);
    profile(d.profile);
    out.word(d.receipt.screen.has_value());
    if (d.receipt.screen) {
        out.word(d.receipt.screen->eligible);
        profile(d.receipt.screen->profile);
    }
    time(d.receipt.screened_at);
    out.word(d.receipt.creation_offset.count());
    out.word(d.receipt.tca_offset.count());
}
/// @brief Refuse an inadmissible archive record and keep the record as the cause.
/// @param issue Provenance failure.
/// @return The revision or lineage stage with the record at fault.
std::unexpected<Failure> reject(manifest::Issue issue) {
    return std::unexpected(
        Failure{issue.reason == manifest::Error::invalid_lineage ? Error::lineage : Error::revision,
                issue});
}

/// @brief Match each nominal and replacement track to a separately received source.
/// @param r Frozen campaign with an admitted inventory and protected object.
/// @param screening Actual shape and geometry digest.
/// @param[out] key Verified event and scenario indexes.
/// @return Success or the mismatched input.
std::expected<void, Failure> bind_products(const Request& r, digest::Hash screening, Binding& key) {
    using manifest::Kind;
    using manifest::Role;
    using Reason = manifest::Error;
    const auto& window = r.nominal.ledger.request();
    const auto primary = *r.nominal.protected_id;
    using Key = std::pair<std::uint64_t, std::uint64_t>;
    std::map<Key, const manifest::Input*> rows;
    for (const auto& x : r.run.inputs) {
        const auto& rev = *x.revision;
        if (x.from > window.begin || x.through < window.end)
            return reject({Reason::outside_support, x.kind, x.subject, x.key, rev.id});
        if (x.kind == Kind::ephemeris && x.subject) rows.emplace(Key{x.subject, rev.id}, &x);
        if ((x.kind == Kind::frames_time && x.hash != offset_digest(r.table)) ||
            (x.kind == Kind::screening && x.hash != screening))
            return reject({Reason::mismatched_product, x.kind, x.subject, x.key, rev.id});
    }
    const auto check = [&](const trajectory::Track& t, Role role,
                           std::uint64_t parent) -> std::expected<void, Failure> {
        const auto it = rows.find({t.id, t.revision});
        if (it == rows.end())
            return reject({Reason::missing_revision, Kind::ephemeris, t.id, 0, t.revision});
        const auto& x = *it->second;
        const auto& rev = *x.revision;
        if (rev.role != role || rev.parent != parent)
            return reject({Reason::invalid_lineage, x.kind, t.id, x.key, t.revision});
        if (t.created && *t.created > r.run.cutoff)
            return reject({Reason::future, x.kind, t.id, x.key, t.revision});
        if (!t.verified || t.created != rev.created || t.producer != rev.producer ||
            t.product != x.hash)
            return reject({Reason::mismatched_product, x.kind, t.id, x.key, t.revision});
        return {};
    };
    std::map<std::uint64_t, const trajectory::Track*> sources;
    for (const auto& t : r.nominal.ledger.tracks()) {
        if (auto ok = check(t, Role::nominal, 0); !ok) return ok;
        sources.emplace(t.id, &t);
        if (t.id == primary)
            key.scenarios.emplace(r.nominal_id,
                                  Binding::Primary{t.revision, r.nominal.ledger.identity()});
    }
    if (!key.scenarios.contains(r.nominal_id) || r.duties.size() + 1 != sources.size())
        return std::unexpected(Error::inventory);
    for (auto d : r.duties) {
        const auto t = sources.find(d.secondary);
        if (!d.event || d.secondary == primary || t == sources.end() ||
            !key.events.emplace(d.event, Binding::Secondary{d.secondary, t->second->revision})
                 .second ||
            !key.duties.emplace(d.secondary, d).second)
            return std::unexpected(Error::inventory);
    }
    std::map<std::uint64_t, const trajectory::Track*> alternatives;
    for (const auto& scenario : r.replacements) {
        if (scenario.ledger.tracks().size() != sources.size())
            return std::unexpected(Error::screening);
        for (const auto& t : scenario.ledger.tracks()) {
            const auto old = sources.find(t.id);
            if (old == sources.end() || old->second->object_id != t.object_id)
                return std::unexpected(Error::screening);
            if (t.id == primary) {
                if (!key.scenarios
                         .emplace(scenario.id,
                                  Binding::Primary{t.revision, scenario.ledger.identity()})
                         .second)
                    return std::unexpected(Error::screening);
                alternatives.emplace(scenario.id, &t);
            } else if (t.provenance != old->second->provenance || !t.verified) {
                return reject({Reason::mismatched_product, Kind::ephemeris, t.id, 0, t.revision});
            }
        }
    }
    if (alternatives.size() != r.required.size()) return std::unexpected(Error::screening);
    for (const auto& duty : r.required) {
        const auto parent = duty.parent_id.value_or(r.nominal_id);
        if (!key.scenarios.contains(parent) || !alternatives.contains(duty.id) ||
            key.scenarios.at(duty.id).ledger != duty.ledger)
            return std::unexpected(Error::screening);
        const auto role = duty.role == rescreen::Role::candidate    ? Role::candidate
                          : duty.role == rescreen::Role::dispersion ? Role::dispersion
                                                                    : Role::reconstruction;
        if (auto ok = check(*alternatives.at(duty.id), role, key.scenarios.at(parent).revision);
            !ok)
            return ok;
    }
    return {};
}
/// @brief Bind supported short-encounter methods to the actual geometric and product inputs.
/// @param r Frozen input records.
/// @return Validated independent identity or an input error.
std::expected<Binding, Failure> bind_request(const Request& r) {
    const auto& p = r.policy;
    std::map<std::uint64_t, const Delivery*> archive;
    for (const auto& d : r.messages)
        if (!d.archive || !archive.emplace(d.archive, &d).second)
            return std::unexpected(Error::inventory);
    if (auto ok = manifest::admit(r.run); !ok) return reject(ok.error());
    const auto bytes = manifest::encode(r.run);
    const auto inventory = orbital_fleet::detail::inventory(r.nominal);
    const auto selected = archive.contains(r.selected) ? archive.at(r.selected) : nullptr;
    if (!bytes || !inventory || !r.nominal.protected_id || !r.nominal_id || !r.pairs_per_job ||
        !selected || !selected->receipt.record.received_at ||
        p.velocity_check < multistep::VelocityCheck::none ||
        p.velocity_check > multistep::VelocityCheck::diagonal_and_cross ||
        !pc::valid_policy(p.covariance_policy) ||
        *selected->receipt.record.received_at > r.run.cutoff || !p.max_samples ||
        !(p.planning.planning_pc > 0 && p.planning.planning_pc <= 1 && p.post_limit > 0 &&
          p.post_limit <= 1))
        return std::unexpected(Error::inventory);
    Binding key{};
    ++key.stats.binds;
    key.stats.manifest_bytes = bytes->size();
    if (auto valid = bind_products(r, inventory->snapshot, key); !valid) return error_of(valid);
    const auto cdm = digest::sha256(selected->kvn);
    const auto population = artifact(r.run, manifest::Kind::catalog);
    if (population == digest::Hash{} ||
        artifact(r.run, manifest::Kind::ephemeris) != r.nominal.ledger.identity() ||
        artifact(r.run, manifest::Kind::covariance) != cdm)
        return std::unexpected(Error::inventory);
    key.run = digest::sha256(*bytes);
    key.population = population;
    key.available = *selected->receipt.record.received_at;
    key.begin = r.nominal.ledger.request().begin;
    key.end = r.nominal.ledger.request().end;
    key.primary = *r.nominal.protected_id;
    key.producer = p.enclosure_provenance;
    for (const auto& x : r.run.inputs)
        key.available = std::max(key.available, x.received);
    orbital_fleet::detail::Writer out("conjkit.ground.v2");
    out.append(digest::sha256(io::decoder_revision));
    out.append(inventory->snapshot);
    out.append(cdm);
    out.append(digest::sha256(sequence::revision));
    out.word(r.selected);
    for (const auto& [id, d] : archive) {
        const auto at = d->receipt.record.received_at;
        if (at && *at > r.run.cutoff) continue;
        if (at) key.available = std::max(key.available, *at);
        key.stats.receipt_bytes += d->kvn.size();
        encode_delivery(out, *d);
    }
    out.word(0); // Archive IDs are strictly positive.
    out.append(offset_digest(r.table));
    out.number(p.planning.planning_pc);
    out.number(p.post_limit);
    out.word(p.review_by.tai_ns);
    out.word(p.max_samples);
    out.word(p.association_ns);
    out.word(p.association.has_value());
    if (const auto& limits = p.association) {
        if (!std::isfinite(limits->position_limit_m) || limits->position_limit_m < 0 ||
            !std::isfinite(limits->velocity_limit_m_s) || limits->velocity_limit_m_s < 0)
            return std::unexpected(Error::inventory);
        out.number(limits->position_limit_m);
        out.number(limits->velocity_limit_m_s);
    }
    out.word(p.reduction);
    out.word(p.integral);
    out.word(p.velocity_check);
    out.word(p.covariance_policy);
    out.word(p.dependence.index());
    if (auto cross = std::get_if<hall::Matrix6>(&p.dependence))
        for (const auto& row : *cross)
            out.vector(row);
    out.word(key.duties.size());
    for (auto [secondary, duty] : key.duties) {
        out.word(secondary);
        out.word(duty.event);
    }
    out.word(r.nominal_id);
    std::vector scenarios(r.required.begin(), r.required.end());
    std::ranges::sort(scenarios, {}, &rescreen::RequiredTrajectory::id);
    std::set<std::uint64_t> candidates, dispersed, reconstructed, ids;
    for (const auto& duty : scenarios) {
        if (!duty.id || !ids.insert(duty.id).second) return std::unexpected(Error::inventory);
        out.word(duty.id);
        out.word(duty.role);
        out.word(duty.parent_id.value_or(0));
        out.append(duty.ledger);
        switch (duty.role) {
        case rescreen::Role::candidate:
            candidates.insert(duty.id);
            break;
        case rescreen::Role::dispersion:
            dispersed.insert(duty.parent_id.value_or(0));
            break;
        case rescreen::Role::reconstruction:
            reconstructed.insert(duty.parent_id.value_or(0));
            break;
        default:
            return std::unexpected(Error::inventory);
        }
    }
    if (candidates.empty() || candidates != dispersed || candidates != reconstructed)
        return std::unexpected(Error::inventory);
    const auto message = io::parse_provider_cdm_kvn(selected->kvn);
    if (!message) return std::unexpected(Failure{Error::message, message.error()});
    if (!message->hbr_m) return std::unexpected(Error::message);
    key.radius_m = *message->hbr_m;
    const auto radius = radius_digest(key.radius_m, r.nominal.volume_profile);
    for (const auto& x : r.run.inputs)
        if (x.kind == manifest::Kind::radius && x.hash != radius)
            return reject(
                {manifest::Error::mismatched_product, x.kind, x.subject, x.key, x.revision->id});
    out.append(p.enclosure_provenance);
    key.model = out.state.finish();
    return key;
}
/// @brief Form a full-domain overlap request from previously verified index entries.
/// @param key Canonical numerical identity.
/// @param event Verified event key.
/// @param scenario Verified nominal or replacement scenario.
/// @return Expected evidence context.
evidence::Scope context(const Binding& key, std::uint64_t event, std::uint64_t scenario) {
    const auto& a = key.scenarios.at(scenario);
    const auto& b = key.events.at(event);
    evidence::Scope scope{key.run,
                          event,
                          scenario,
                          key.begin,
                          key.end,
                          sequence::Code::independent_enclosure,
                          key.model,
                          evidence::Predicate::overlap,
                          evidence::Quantity::probability,
                          sequence::Support::interval};
    scope.origin = key.begin;
    scope.identity = {
        key.primary, b.id,      a.revision, b.revision, key.radius_m, sequence::Provider::ephemeris,
        a.ledger,    key.model, a.ledger,   key.model,  key.model,    key.producer};
    return scope;
}
/// @brief Compare canonical states at a common epoch in identical axes.
/// @param knot Original OEM state.
/// @param reported Selected CDM state.
/// @param limits Optional position and velocity limits for independent estimates.
/// @return Exact match for a shared state or both independent vector norms within limits.
bool matches_state(const CartesianState& knot, const io::State& reported,
                   const std::optional<IndependentAssociation>& limits) {
    if (!limits)
        return knot.position_m == reported.position_m && knot.velocity_mps == reported.velocity_m_s;
    const auto residual = [](const auto& a, const auto& b) {
        return numerics::norm({a[0] - b[0], a[1] - b[1], a[2] - b[2]});
    };
    return residual(knot.position_m, reported.position_m) <= limits->position_limit_m &&
           residual(knot.velocity_mps, reported.velocity_m_s) <= limits->velocity_limit_m_s;
}

/// @brief Require the selected message state at the original protected and secondary knots.
/// @param ledger Nominal normalized controls.
/// @param id Expected role ID.
/// @param object Original CDM state in meters and meters per second.
/// @param epoch CDM TCA.
/// @param limits Optional limits for independently estimated states.
/// @return False for mismatched products, epochs, frames or states.
bool agrees(const trajectory::Ledger& ledger, std::uint64_t id, const io::CdmObject& object,
            Instant epoch, const std::optional<IndependentAssociation>& limits) {
    if (epoch < ledger.request().begin || epoch > ledger.request().end) return false;
    auto tracks = ledger.tracks();
    const auto t = std::ranges::find(tracks, id, &trajectory::Track::id);
    if (t == tracks.end() || t->object_id != object.international_designator ||
        object.frame != ledger.request().frame)
        return false;
    bool matched = false;
    for (const auto& arc : t->arcs) {
        if (arc.status != trajectory::Status::available || epoch < arc.state.begin ||
            epoch > arc.state.end)
            continue;
        if (arc.state.begin != epoch && arc.state.end != epoch) return false;
        const auto& state = arc.state.samples[arc.state.end == epoch];
        if (!matches_state(state, object.state, limits)) return false;
        matched = true;
    }
    return matched;
}
/// @brief Decode only available messages. Resolve each creation and encounter offset separately.
/// @param r Input history.
/// @param[out] message Active study record.
/// @return All available receipts or a provenance error.
std::expected<std::vector<history::Receipt>, Failure> decode(const Request& r,
                                                             std::optional<io::Cdm>& message) {
    std::vector<history::Receipt> receipts;
    std::map<std::tuple<std::uint64_t, std::uint64_t, std::uint32_t>, digest::Hash> revisions;
    for (const auto& d : r.messages) {
        const auto& record = d.receipt.record;
        if (record.received_at && *record.received_at > r.run.cutoff) continue;
        if (!d.provider || !record.revision || !record.message_id ||
            record.primary != *r.nominal.protected_id)
            return std::unexpected(Error::history);
        const auto hash = digest::sha256(d.kvn);
        auto [it, inserted] =
            revisions.emplace(std::tuple{d.provider, record.message_id, record.revision}, hash);
        if (!inserted && it->second != hash) return std::unexpected(Error::history);
        auto cdm = io::parse_provider_cdm_kvn(d.kvn);
        if (!cdm) return std::unexpected(Failure{Error::message, cdm.error()});
        const auto tracks = r.nominal.ledger.tracks();
        for (std::size_t i = 0; i < 2; ++i) {
            auto track = std::ranges::find(tracks, i == 0 ? record.primary : record.secondary,
                                           &trajectory::Track::id);
            if (track == tracks.end() ||
                track->object_id != cdm->objects[i].international_designator)
                return std::unexpected(Error::message);
        }
        auto event = analysis::observation(*cdm, d.receipt);
        const auto tca = io::resolve(cdm->tca, r.table);
        const auto created = io::resolve(cdm->header.creation_date, r.table);
        if (!event || !tca || !created || *created != event->observation.created_at ||
            *tca != event->tca->earliest())
            return std::unexpected(Error::message);
        if (!record.received_at || *created > *record.received_at)
            return reject({record.received_at ? manifest::Error::creation_after_receipt
                                              : manifest::Error::missing_receipt,
                           manifest::Kind::covariance, record.secondary, d.archive,
                           record.revision});
        if (d.archive == r.selected) {
            for (const auto& x : r.run.inputs)
                if (x.kind == manifest::Kind::covariance && !x.subject &&
                    (x.revision->created != *created || x.revision->id != record.revision ||
                     x.revision->producer != digest::sha256(cdm->header.originator) ||
                     x.received != *record.received_at))
                    return reject({manifest::Error::mismatched_product, x.kind, record.secondary,
                                   x.key, record.revision});
            if (!cdm->hbr_m || !record.cdm_received ||
                !agrees(r.nominal.ledger, record.primary, cdm->objects[0], *tca,
                        r.policy.association) ||
                !agrees(r.nominal.ledger, record.secondary, cdm->objects[1], *tca,
                        r.policy.association))
                return std::unexpected(Error::message);
            message = std::move(*cdm);
        }
        receipts.push_back({d.archive, d.provider, *event, d.profile, d.valid_until});
    }
    if (!message) return std::unexpected(Error::message);
    return receipts;
}
/// @brief Derive linkage exclusively from actual delivery and revision history.
/// @param row Archived observation with known effective receipt.
/// @return Trigger including the first invalid instant.
audit::Trigger trigger(const history::Row& row) {
    const auto& o = row.receipt.event.observation;
    return {o.message_id, o.revision,           row.effective_receipt,
            o.created_at, row.receipt.provider, row.inactive_since,
            o.canceled};
}
/// @brief Distinct independent enclosures indexed by event and scenario.
using Records = std::map<std::pair<std::uint64_t, std::uint64_t>, evidence::Record>;
/// @brief Reject missing, late, ambiguous and inapplicable support.
/// @param records Submitted records.
/// @param s Required scope.
/// @param cutoff Information boundary.
/// @param now Review time.
/// @return A record suitable for the declared claim, if present.
std::optional<evidence::Record> supported(const Records& records, const evidence::Scope& s,
                                          Instant cutoff, Instant now) {
    auto it = records.find({s.event, s.scenario});
    if (it == records.end() || it->second.received > cutoff || !evidence::bound(s, it->second, now))
        return {};
    return it->second;
}
/// @brief Check all alternative trajectories against one independent duty.
/// @param r Source request.
/// @param key Canonical identities.
/// @param v Outside workflow information.
/// @param campaign Full geometric analysis.
/// @param records Independent numerical bounds.
/// @param d Ordered pair duty.
/// @return Per-alternative review totals.
std::expected<Secondary, Failure> alternatives(const Request& r, const Binding& key,
                                               const Review& v, const rescreen::Campaign& campaign,
                                               const Records& records, Duty d) {
    std::vector<evidence::Scope> scopes;
    std::vector<std::uint64_t> required;
    std::vector<audit::Variant> cases;
    for (const auto& scenario : campaign.scenarios) {
        auto scope = context(key, d.event, scenario.id);
        scopes.push_back(scope);
        required.push_back(scenario.id);
        const auto& pairs = scenario.study.pairs;
        auto pair = std::ranges::find(pairs, d.secondary, &orbital_fleet::Pair::secondary);
        const bool complete = pair != pairs.end() && !pair->detail.unavailable &&
                              !pair->detail.limited && !pair->detail.uncertain_contact;
        const bool separate = complete && pair->detail.visits.empty();
        auto support = supported(records, scope, r.run.cutoff, v.now);
        cases.push_back({scenario.id,
                         key.run,
                         r.run.valid_until,
                         complete,
                         separate,
                         separate,
                         v.independent_check,
                         {},
                         support});
    }
    const audit::Review policy{key.run,
                               v.now,
                               r.policy.post_limit,
                               v.coordinated,
                               v.acknowledged,
                               v.analyst_reviewed,
                               v.independent_check,
                               scopes};
    auto findings = audit::review(policy, required, cases);
    if (!findings) return std::unexpected(Failure{Error::evidence, findings.error()});
    return Secondary{d, *findings};
}
/// @brief Prove that all uncertain sphere cells belong to localized crossings of one visit.
/// @param pair One ordered pair with a separately certified unique range minimum.
/// @param plan Volume history supplying the physical membership predicate.
/// @return True only for a fixed sphere with monotone, bracketed transitions.
bool localized_crossings(const orbital_fleet::Pair& pair, const orbital_fleet::Plan& plan) {
    const auto& s = pair.detail;
    if (s.visits.size() != 1 || !s.visits.front().confirmed || s.unavailable || s.limited)
        return false;
    double radius = 0.;
    for (const auto& volume : plan.volumes) {
        if (!volume || volume->dimension_error_m != 0.) return false;
        for (const auto* shape : {&volume->first, &volume->last}) {
            const auto* ball = std::get_if<screen::Sphere>(shape);
            if (!ball || (radius != 0. && radius != ball->radius_m)) return false;
            radius = ball->radius_m;
        }
    }
    // The same radius applies on both sides. Require an exterior and an
    // interior witness for each unresolved band, and strict monotonicity.
    using enum screen::Occupancy;
    for (std::size_t i = 0; i < s.cells.size();) {
        if (s.cells[i].occupancy != unresolved) {
            ++i;
            continue;
        }
        if (!i) return false;
        const auto from = s.cells[i - 1].occupancy;
        const auto direction =
            from == outside ? screen::RangeTrend::decreasing : screen::RangeTrend::increasing;
        while (i < s.cells.size() && s.cells[i].occupancy == unresolved) {
            if (s.cells[i].trend != direction || s.cells[i].stop != schedule::Stop::tolerance)
                return false;
            ++i;
        }
        if (i == s.cells.size() || s.cells[i].occupancy == from) return false;
    }
    return true;
}

/// @brief Require the inscribed sphere of each endpoint to include the full hard body.
/// @param volume Shape in local axes. Rotation cannot shrink an inscribed sphere.
/// @param radius Combined hard-body radius.
/// @param error Maximum inward dimensional uncertainty.
/// @return True for an adequate sphere, box or ellipsoid with linear dimension changes.
bool contains(const screen::Volume& volume, double radius, double error) {
    if (!std::isfinite(error) || error < 0.) return false;
    const auto lower =
        error == 0. ? radius
                    : std::nextafter(radius + error, std::numeric_limits<double>::infinity());
    if (const auto* sphere = std::get_if<screen::Sphere>(&volume)) return sphere->radius_m >= lower;
    if (const auto* box = std::get_if<screen::Box>(&volume))
        return std::ranges::min(box->half_widths_m) >= lower;
    return std::ranges::min(std::get<screen::Ellipsoid>(volume).semi_axes_m) >= lower;
}
/// @brief Independently screen a sphere larger than the physical radius for a lower distance bound.
/// @param plan Nominal geometric request.
/// @param secondary Active comparison.
/// @param radius Combined hard-body radius.
/// @return Conservative distance interval for overlap classification, absent on gaps.
std::optional<MissMeters> separation(const orbital_fleet::Plan& plan, std::uint64_t secondary,
                                     double radius) {
    const screen::Sphere guard{2. * radius};
    if (!std::isfinite(guard.radius_m)) return {};
    const std::vector<std::optional<schedule::Sweep>> volumes(plan.volumes.size(),
                                                              schedule::Sweep{guard, guard});
    auto study = orbital_fleet::scan({plan.ledger, volumes, digest::sha256("conjkit.guard.v1"),
                                      plan.options, plan.protected_id});
    if (!study || !study->classified()) return {};
    const auto pair = std::ranges::find(study->pairs, secondary, &orbital_fleet::Pair::secondary);
    if (pair == study->pairs.end()) return {};
    const auto lower = pair->detail.visits.empty() ? guard.radius_m : 0.;
    auto interval = MissMeters::enclosure(lower, std::numeric_limits<double>::max());
    if (!interval) return {};
    return *interval;
}
} // namespace

std::string_view cause_name(const Failure& failure) noexcept {
    struct Name {
        std::string_view operator()(std::monostate) const noexcept { return {}; }
        std::string_view operator()(const manifest::Issue& issue) const noexcept {
            return manifest::error_name(issue.reason);
        }
        std::string_view operator()(const io::ParseError& error) const noexcept {
            return error.reason;
        }
        std::string_view operator()(const rescreen::BoundedFailure& bounded) const noexcept {
            return std::visit([](auto error) { return error_name(error); }, bounded);
        }
        std::string_view operator()(history::Error error) const noexcept {
            return history::error_name(error);
        }
        std::string_view operator()(multistep::Error error) const noexcept {
            return multistep::error_name(error);
        }
        std::string_view operator()(assessment::Error error) const noexcept {
            return assessment::error_name(error);
        }
        std::string_view operator()(audit::Error error) const noexcept {
            return audit::error_name(error);
        }
    };
    return std::visit(Name{}, failure.cause);
}

std::expected<Prepared, Failure> prepare(const Request& request) {
    auto key = bind_request(request);
    if (!key) return error_of(key);
    return Prepared{std::make_shared<const Binding>(std::move(*key))};
}
PreparationStats Prepared::stats() const noexcept {
    return index_ ? index_->stats : PreparationStats{};
}
std::expected<evidence::Scope, Error> Prepared::scope(std::uint64_t event,
                                                      std::uint64_t scenario) const {
    if (!index_ || !index_->events.contains(event) || !index_->scenarios.contains(scenario))
        return std::unexpected(Error::inventory);
    return context(*index_, event, scenario);
}
std::expected<evidence::Scope, Failure> scope(const Request& request, std::uint64_t event,
                                              std::uint64_t scenario) {
    auto index = prepare(request);
    if (!index) return error_of(index);
    return index->scope(event, scenario);
}
bool Result::ready_for_review() const noexcept {
    return reconciled && currency == manifest::Change::current && campaign.complete() &&
           !unassessed && assessment.priority != assessment::Priority::review &&
           !assessment.overdue && !assessment.stale && !assessment.incomplete &&
           !calculation.trace.review && !observation.unresolved && audit.complete() &&
           !secondaries.empty() && std::ranges::all_of(secondaries, [](const Secondary& s) {
               return s.findings.ready_for_review();
           });
}
std::expected<Result, Failure> replay(const Request& r, const Review& v) {
    const auto completion = v.calculated.value_or(v.now);
    if (completion < r.run.cutoff || completion > v.now) return std::unexpected(Error::clock);
    const auto key = bind_request(r);
    if (!key) return error_of(key);
    std::optional<io::Cdm> message;
    auto receipts = decode(r, message);
    if (!receipts) return error_of(receipts);
    for (const auto& sweep : r.nominal.volumes)
        if (sweep && (!contains(sweep->first, *message->hbr_m, sweep->dimension_error_m) ||
                      !contains(sweep->last, *message->hbr_m, sweep->dimension_error_m)))
            return std::unexpected(Error::screening);
    const auto& selected = *std::ranges::find(*receipts, r.selected, &history::Receipt::archive_id);
    const auto& obs = selected.event.observation;
    if (!key->duties.contains(obs.secondary)) return std::unexpected(Error::inventory);
    const auto event = key->duties.at(obs.secondary).event;
    const auto expected = context(*key, event, r.nominal_id);
    std::vector<std::uint64_t> objects;
    for (auto d : r.duties)
        objects.push_back(d.secondary);
    auto campaign = rescreen::bounded(r.nominal, {r.nominal.ledger.identity(), objects, r.required},
                                      r.replacements, r.run, r.pairs_per_job);
    if (!campaign) return std::unexpected(Failure{Error::screening, campaign.error()});
    auto currency = rescreen::current(*campaign, r.run, v.latest, v.now);
    if (!currency) return std::unexpected(Failure{Error::inventory, currency.error()});
    // Later receipts can invalidate review. They cannot rewrite the cutoff replay.
    if (*currency == manifest::Change::current) {
        for (const auto& d : r.messages) {
            const auto at = d.receipt.record.received_at;
            if (at && r.run.cutoff < *at && *at <= v.now)
                *currency = manifest::Change::dependencies;
        }
        if (selected.valid_until && *selected.valid_until <= v.now)
            *currency = manifest::Change::expired;
    }
    const bool reconciled = !v.workers || shards::matches(*v.workers, key->run, campaign->nominal);
    auto& pairs = campaign->nominal.pairs;
    const auto focus = std::ranges::find(pairs, obs.secondary, &orbital_fleet::Pair::secondary);
    if (focus == pairs.end()) return std::unexpected(Error::inventory);
    const auto tca = orbital_fleet::minimum(*focus, r.nominal.ledger);
    const auto bracket = tca.value_or(*TcaWindow::between(expected.begin, expected.end));
    const auto study_epoch = selected.event.tca->earliest();
    const std::array local{history::Local{
        {obs.primary, obs.secondary, selected.provider, r.selected, event}, bracket}};
    auto history = history::replay(*receipts, local, {r.run.cutoff, r.policy.association_ns});
    if (!history) return std::unexpected(Failure{Error::history, history.error()});
    const auto active = std::ranges::find_if(
        history->rows, [&](const auto& row) { return row.receipt.archive_id == r.selected; });
    if (active == history->rows.end() || !active->active_at(r.run.cutoff))
        return std::unexpected(Error::message);
    bool uncertain = !tca || study_epoch < bracket.earliest() || study_epoch > bracket.latest() ||
                     !history->unknown_receipt.empty() || !reconciled ||
                     *currency != manifest::Change::current ||
                     active->association != history::Association::unique ||
                     !campaign->nominal.classified();
    std::optional<audit::Trigger> alert;
    bool linked = true;
    for (const auto& row : history->rows) {
        const auto& observation = row.receipt.event.observation;
        if (!row.reporting || row.inconsistent_time || row.conflict) uncertain = true;
        if (observation.can_received && !observation.canceled) {
            const auto delivered = trigger(row);
            if ((alert && *alert != delivered) || row.association != history::Association::unique ||
                row.conflict || row.inconsistent_time || !row.reporting)
                linked = false;
            alert = delivered;
        }
        if (row.active_at(r.run.cutoff) && row.association != history::Association::unique)
            uncertain = true;
    }
    if (alert) {
        const bool obligation = std::ranges::any_of(v.labels, [&](const audit::Label& l) {
            return l.event.primary == obs.primary && l.event.secondary == obs.secondary &&
                   l.emergency && l.deadline && l.trigger == alert;
        });
        uncertain |= !linked || !obligation;
    }
    multistep::Options options{};
    options.plan.recompute = true;
    options.velocity_check = r.policy.velocity_check;
    options.covariance_policy = r.policy.covariance_policy;
    options.plan.reduction = r.policy.reduction;
    options.plan.integral = r.policy.integral;
    options.orbit.max_samples = r.policy.max_samples;
    auto inputs = expected.identity;
    inputs.provenance = key->model;
    inputs.transport = digest::sha256("conjkit.multistep.cdm.v1");
    options.identity = multistep::Binding{obs.primary,  obs.secondary, event, key->run,
                                          r.nominal_id, key->model,    inputs};
    auto calc = multistep::run(*message, r.table, r.policy.dependence, options);
    if (!calc) return std::unexpected(Failure{Error::probability, calc.error()});
    auto estimate =
        evidence::from_trace(expected, calc->trace, completion, r.run.valid_until, key->model);
    estimate.retrospective = completion > r.run.cutoff;
    uncertain |= calc->trace.review || calc->trace.adopted != sequence::Code::plane ||
                 !calc->geometry || calc->geometry->offset_s != 0 || !calc->trace.pc;
    Records records;
    std::set<std::uint64_t> events;
    for (const auto& d : r.duties)
        events.insert(d.event);
    std::vector<evidence::Record> visible;
    for (const auto& x : v.bounds) {
        // Filter before enforcing uniqueness. Newer observations cannot replace a frozen bound.
        if (x.received > r.run.cutoff) continue;
        if (!events.contains(x.scope.event) || !key->scenarios.contains(x.scope.scenario) ||
            !records.emplace(std::pair{x.scope.event, x.scope.scenario}, x).second)
            return std::unexpected(Error::evidence);
        if (!x.created || *x.created < key->available || *x.created > x.received ||
            x.retrospective || x.calculated)
            records.at({x.scope.event, x.scope.scenario}).status = evidence::Status::unavailable;
        visible.push_back(records.at({x.scope.event, x.scope.scenario}));
    }
    std::vector<Secondary> secondaries;
    std::size_t unassessed = 0;
    for (auto [secondary, d] : key->duties) {
        auto finding = alternatives(r, *key, v, *campaign, records, d);
        if (!finding) return error_of(finding);
        unassessed += finding->findings.unresolved;
        secondaries.push_back(*finding);
        const auto pair = std::ranges::find(pairs, secondary, &orbital_fleet::Pair::secondary);
        const auto scope = context(*key, d.event, r.nominal_id);
        const auto support = supported(records, scope, r.run.cutoff, v.now);
        const bool unresolved =
            pair == pairs.end() || pair->detail.limited || pair->detail.unavailable ||
            (pair->detail.uncertain_contact &&
             (secondary != obs.secondary || !tca || !localized_crossings(*pair, r.nominal))) ||
            !support ||
            (secondary != obs.secondary &&
             (!pair->detail.visits.empty() ||
              evidence::bound(scope, *support, v.now)->high >= r.policy.planning.planning_pc));
        unassessed += unresolved;
        uncertain |= unresolved;
    }
    const auto support = supported(records, expected, r.run.cutoff, v.now);
    if (support && calc->trace.pc) {
        auto bound = evidence::bound(expected, *support, v.now);
        uncertain |= *calc->trace.pc < bound->low || *calc->trace.pc > bound->high;
    }
    assessment::Evidence ctx{};
    ctx.observed_emergency = alert.has_value();
    ctx.coverage_complete = !uncertain;
    ctx.review_by = r.policy.review_by;
    ctx.valid_until = r.run.valid_until;
    ctx.miss = separation(r.nominal, obs.secondary, *message->hbr_m);
    ctx.radius = *MissMeters::enclosure(*message->hbr_m, *message->hbr_m);
    auto disposition =
        evidence::assess(ctx, expected, support ? *support : estimate, r.policy.planning, v.now);
    auto point = evidence::assess(ctx, estimate.scope, estimate, r.policy.planning, v.now);
    if (!disposition || !point)
        return std::unexpected(
            Failure{Error::evidence, disposition ? point.error() : disposition.error()});
    if (point->high_estimate) {
        disposition->high_estimate = true;
        disposition->priority = assessment::Priority::plan;
    }
    uncertain |= disposition->priority == assessment::Priority::review ||
                 disposition->probability == Match::unknown || !ctx.miss;
    audit::Observation observation{{event, obs.primary, obs.secondary, bracket},
                                   disposition->priority,
                                   alert.has_value(),
                                   uncertain,
                                   false,
                                   {},
                                   alert};
    for (auto action : v.actions) {
        // Never infer a response link from an action timestamp alone.
        if (!linked || !alert || !action.trigger || *action.trigger != *alert)
            action.trigger.reset();
        observation.retries.push_back(action);
    }
    auto rules = v.rules;
    if (unassessed > std::numeric_limits<std::size_t>::max() - rules.unassessed)
        return std::unexpected(Error::audit);
    rules.unassessed += unassessed;
    auto audit = audit::verify(v.truth, v.labels, {r.run.cutoff, key->population},
                               std::span{&observation, 1}, rules);
    if (!audit) return std::unexpected(Failure{Error::audit, audit.error()});
    return Result{std::move(*campaign),
                  *currency,
                  std::move(*calc),
                  estimate,
                  std::move(*history),
                  *disposition,
                  std::move(observation),
                  std::move(*audit),
                  std::move(secondaries),
                  std::move(visible),
                  unassessed,
                  reconciled};
}
} // namespace conjkit::ground
