/**
 * @file orbital_rescreen.cpp
 * @brief Associate bounded visits by ordered role, source interval, boundary side and time.
 * @author Watson
 */
#include <conjkit/orbital_rescreen.hpp>
#include <conjkit/errors.hpp>
#include "orbital_inventory.hpp"
#include "visit_support.hpp"

#include <algorithm>
#include <map>
#include <set>

namespace conjkit::rescreen {
namespace {
using orbital_fleet::Plan;
using orbital_fleet::Study;

/// @brief Keep exact source-slab and dyadic coordinates. Do not round to calendar epochs.
using Time = schedule::detail::Point;

/// @brief One continuous portion of an original visit and its possible associations.
struct Piece {
    VisitRef ref;          ///< Snapshot and immutable cell range of this piece.
    Time begin;            ///< Inclusive left endpoint by slab and normalized time.
    Time end;              ///< Inclusive right endpoint by slab and normalized time.
    std::size_t matches{}; ///< Number of intersecting candidate pieces.
    std::size_t partner{}; ///< Index of the final intersecting piece, used only for a unique match.
    bool uncovered{};      ///< Comparison history missing somewhere within this time bracket.
    std::optional<schedule::detail::Interior> inside{}; ///< Connected, proved contact.
    VisitTopology topology{}; ///< Overlap relationship before one-to-one matching.
};

/// @brief Check for a physical break between two consecutive retained cells.
/// @param pair Pair timeline in which to check continuity.
/// @param i First cell of the potential new segment, strictly positive.
/// @return True when the visits must be compared on independent sides of an edge.
bool split(const orbital_fleet::Pair& pair, std::size_t i) {
    const auto a = pair.detail.cells[i - 1].slab;
    const auto b = pair.detail.cells[i].slab;
    if (a == b) return false;
    return pair.detail.boundaries[b].impulse;
}

/// @brief Resolve a candidate's exact time support and side-specific confirmation.
/// @param study Geometric screen.
/// @param index Ordered pair index.
/// @param other Corresponding pair in the other screen.
/// @param sphere Whether monotone range proves monotone membership.
/// @return Disjoint visit pieces separated at physical breaks.
std::vector<Piece> pieces(const Study& study, std::size_t index, const orbital_fleet::Pair& other,
                          bool sphere) {
    const auto& pair = study.pairs[index];
    const auto& detail = pair.detail;
    std::vector<Piece> result;
    for (std::size_t j = 0; j < detail.visits.size(); ++j) {
        const auto& v = detail.visits[j];
        auto first = v.first_cell;
        while (first < v.end_cell) {
            auto end = first;
            bool confirmed = false, gap = false;
            do {
                const auto& cell = detail.cells[end++];
                const auto s = cell.slab;
                using enum screen::Occupancy;
                confirmed |= cell.occupancy == inside ||
                             (cell.begin_fraction == 0 && detail.boundaries[s].after == inside) ||
                             (cell.end_fraction == 1 && detail.boundaries[s + 1].before == inside);
                gap |= other.detail.slabs[s].status != schedule::Status::analyzed;
            } while (end < v.end_cell && !split(pair, end));
            const auto& left = detail.cells[first];
            const auto& right = detail.cells[end - 1];
            Time stop{right.slab, right.end_fraction};
            // A shared regular boundary is one instant. Discontinuous limits stay distinct.
            if (right.end_fraction == 1. && !detail.boundaries[right.slab + 1].impulse &&
                !other.detail.boundaries[right.slab + 1].impulse)
                stop = {right.slab + 1, 0.};
            result.push_back({{study.snapshot, index, j, first, end, confirmed},
                              {left.slab, left.begin_fraction},
                              stop,
                              0,
                              0,
                              gap,
                              schedule::detail::interior(detail, first, end, sphere)});
            first = end;
        }
    }
    return result;
}

/// @brief Compare only physical sides that actually touch a retained visit.
/// @param left Original pair, aligned by the campaign inventory.
/// @param p Original piece.
/// @param right Replacement pair.
/// @param q Replacement piece.
/// @return True for one-to-one support with matching incident impulse limits.
bool compatible(const orbital_fleet::Pair& left, const Piece& p, const orbital_fleet::Pair& right,
                const Piece& q) {
    if (left.primary != right.primary || left.secondary != right.secondary ||
        left.secondary_source != right.secondary_source || !p.inside || !q.inside ||
        p.inside->end < q.inside->begin || q.inside->end < p.inside->begin)
        return false;
    const auto touches = [](const orbital_fleet::Pair& pair, const Piece& piece) {
        const auto& first = pair.detail.cells[piece.ref.first_cell];
        const auto& last = pair.detail.cells[piece.ref.end_cell - 1];
        const auto& edges = pair.detail.boundaries;
        std::pair<std::optional<Instant>, std::optional<Instant>> sides;
        if (first.begin_fraction == 0. && edges[first.slab].impulse)
            sides.first = edges[first.slab].time;
        if (last.end_fraction == 1. && edges[last.slab + 1].impulse)
            sides.second = edges[last.slab + 1].time;
        return sides;
    };
    return touches(left, p) == touches(right, q);
}

/// @brief Compare ordered pairs without collapsing multiple visits in one slab.
/// @param original Earlier bounded analysis.
/// @param replacement Candidate or realized trajectory study.
/// @param sphere Whether the shared profile is a fixed sphere.
/// @return One-to-one associations and individual removed, new, ambiguous and uncovered pieces.
std::vector<VisitDelta> compare(const Study& original, const Study& replacement, bool sphere) {
    std::map<std::uint64_t, std::size_t> by_id;
    for (std::size_t j = 0; j < replacement.pairs.size(); ++j)
        by_id.emplace(replacement.pairs[j].secondary, j);
    std::vector<VisitDelta> result;
    for (std::size_t i = 0; i < original.pairs.size(); ++i) {
        const auto& left = original.pairs[i];
        const auto j = by_id.at(left.secondary);
        const auto& right = replacement.pairs[j];
        auto before = pieces(original, i, right, sphere);
        auto after = pieces(replacement, j, left, sphere);
        // A competing unresolved visit anywhere on either timeline could invalidate
        // an unmatched conclusion, even if this pair of outer brackets is disjoint.
        const bool unresolved =
            left.detail.limited || right.detail.limited ||
            std::ranges::any_of(before, [](const auto& p) { return !p.inside; }) ||
            std::ranges::any_of(after, [](const auto& p) { return !p.inside; });
        std::size_t start = 0;
        for (std::size_t a = 0; a < before.size(); ++a) {
            auto& p = before[a];
            while (start < after.size() && after[start].end < p.begin)
                ++start;
            for (auto b = start; b < after.size() && after[b].begin <= p.end; ++b) {
                ++p.matches;
                p.partner = b;
                ++after[b].matches;
                after[b].partner = a;
            }
        }
        using enum VisitChange;
        auto unmatched = [unresolved](const Piece& p, VisitChange absent,
                                      const schedule::Study& other) {
            if (p.uncovered || (!p.matches && other.unavailable)) return uncovered;
            if (p.matches || !p.ref.confirmed || unresolved) return ambiguous;
            return absent;
        };
        // Intersecting pieces occupy consecutive indices in either time-ordered list.
        // Visit each overlap at most twice even when a single long bracket covers many pieces.
        auto classify = [](std::vector<Piece>& pieces, std::vector<Piece>& others,
                           VisitTopology kind) {
            for (auto& piece : pieces) {
                if (piece.matches < 2) continue;
                auto partners =
                    std::span(others).subspan(piece.partner + 1 - piece.matches, piece.matches);
                piece.topology =
                    std::ranges::any_of(partners, [](const auto& q) { return q.matches > 1; })
                        ? VisitTopology::many_to_many
                        : kind;
                for (auto& q : partners)
                    if (q.matches == 1) q.topology = piece.topology;
            }
        };
        classify(before, after, VisitTopology::split);
        classify(after, before, VisitTopology::merged);
        for (const auto& p : before) {
            if (p.matches == 1 && after[p.partner].matches == 1) {
                const auto& q = after[p.partner];
                const auto kind = p.uncovered || q.uncovered ? uncovered
                                  : left.detail.limited || right.detail.limited ||
                                          !p.ref.confirmed || !q.ref.confirmed ||
                                          !compatible(left, p, right, q)
                                      ? ambiguous
                                  : p.begin == q.begin && p.end == q.end ? repeated
                                                                         : shifted;
                result.push_back({left.primary, left.secondary, kind, p.ref, q.ref});
            } else {
                result.push_back({left.primary,
                                  left.secondary,
                                  unmatched(p, removed, right.detail),
                                  p.ref,
                                  {},
                                  p.topology});
            }
        }
        for (const auto& q : after)
            if (q.matches != 1 || before[q.partner].matches != 1)
                result.push_back({left.primary,
                                  left.secondary,
                                  unmatched(q, introduced, left.detail),
                                  {},
                                  q.ref,
                                  q.topology});
    }
    return result;
}

/// @brief Verify common timing, geometry context and unchanged secondary products.
/// @param plan Nominal catalog.
/// @param replacement Candidate ledger.
/// @return True when each comparison has exactly the required source context.
bool aligned(const Plan& plan, const trajectory::Ledger& replacement) {
    const auto& a = plan.ledger.request();
    const auto& b = replacement.request();
    if (a.frame != b.frame || a.max_spacing != b.max_spacing ||
        a.default_profile != b.default_profile ||
        !std::ranges::equal(plan.ledger.edges(), replacement.edges()) ||
        plan.ledger.tracks().size() != replacement.tracks().size())
        return false;
    std::map<std::uint64_t, const trajectory::Track*> sources;
    for (const auto& track : replacement.tracks())
        sources.emplace(track.id, &track);
    for (const auto& track : plan.ledger.tracks()) {
        const auto it = sources.find(track.id);
        if (it == sources.end() || track.object_id != it->second->object_id) return false;
        if (track.id != *plan.protected_id && track.provenance != it->second->provenance)
            return false;
    }
    return true;
}

/// @brief Run a direct or partitioned screen, retaining successful unresolved geometric results.
/// @param plan Borrowed source models and profile.
/// @param context Manifest digest identifying this campaign.
/// @param width Maximum pairs per local worker or zero for a direct screen.
/// @return Geometric result or an explicit execution failure.
std::expected<Study, BoundedFailure> screen_plan(const Plan& plan, digest::Hash context,
                                                 std::size_t width) {
    if (!width) {
        auto study = orbital_fleet::scan(plan);
        if (!study)
            return std::unexpected(
                std::visit([](auto e) -> BoundedFailure { return e; }, study.error()));
        return std::move(*study);
    }
    // A worker stops for the reason a direct screen would, so its failure passes through.
    const auto forward = [](const shards::BoundedFailure& failure) {
        return std::unexpected(std::visit([](auto e) -> BoundedFailure { return e; }, failure));
    };
    const auto jobs = shards::Inventory::freeze(plan, context, width);
    if (!jobs) return forward(jobs.error());
    std::vector<shards::BoundedPacket> packets;
    packets.reserve(jobs->size());
    for (std::size_t i = 0; i < jobs->size(); ++i) {
        auto packet = jobs->execute(*jobs->task(i));
        if (!packet) return forward(packet.error());
        packets.push_back(std::move(*packet));
    }
    auto report = jobs->join(packets);
    if (!report.reconciled()) return std::unexpected(BoundedError::worker_failure);
    return std::move(report.study);
}

/// @brief Encode one optional exact location in a normalized campaign.
/// @param[in,out] out Versioned digest stream.
/// @param location Role, visit and cell range in a geometric study.
void record(orbital_fleet::detail::Writer& out, const std::optional<VisitRef>& location) {
    out.word(bool(location));
    if (!location) return;
    out.append(location->snapshot);
    out.word(location->pair);
    out.word(location->visit);
    out.word(location->first_cell);
    out.word(location->end_cell);
    out.word(location->confirmed);
}

/// @brief Bind manifest, geometry, scenario relationships and exact associations.
/// @param campaign Complete ordered campaign.
/// @return Artifact identity independent of request order and worker partition width.
digest::Hash identity(const Campaign& campaign) noexcept {
    orbital_fleet::detail::Writer out("conjkit.orbital-rescreen.campaign.v2");
    out.append(campaign.manifest);
    out.word(campaign.interruptions.size());
    for (const auto& issue : campaign.interruptions) {
        out.word(issue.scenario);
        out.word(issue.transition.object);
        out.word(issue.transition.epoch.tai_ns);
        out.word(issue.transition.status);
    }
    out.append(shards::study_identity(campaign.nominal));
    out.word(campaign.scenarios.size());
    for (const auto& scenario : campaign.scenarios) {
        out.word(scenario.id);
        out.word(scenario.role);
        out.word(scenario.parent_id.value_or(0));
        out.append(shards::study_identity(scenario.study));
        for (const auto* records : {&scenario.changes, &scenario.against_candidate}) {
            out.word(records->size());
            for (const auto& change : *records) {
                out.word(change.primary);
                out.word(change.secondary);
                out.word(change.change);
                out.word(change.topology);
                record(out, change.nominal);
                record(out, change.replacement);
            }
        }
    }
    return out.state.finish();
}
} // namespace

std::expected<Campaign, BoundedFailure> bounded(const orbital_fleet::Plan& plan,
                                                const Requirements& required,
                                                std::span<const Replacement> variants,
                                                const manifest::Run& run,
                                                std::size_t pairs_per_shard) {
    using enum BoundedError;
    if (!plan.protected_id) return std::unexpected(primary_required);
    if (required.nominal != plan.ledger.identity()) return std::unexpected(stale);
    const auto manifest = manifest::encode(run);
    if (!manifest) return error_of(manifest);
    const std::set<std::uint64_t> comparison(required.secondaries.begin(),
                                             required.secondaries.end());
    if (comparison.empty() || comparison.contains(*plan.protected_id) ||
        comparison.size() != required.secondaries.size() ||
        comparison.size() + 1 != plan.ledger.tracks().size())
        return std::unexpected(invalid_inventory);
    for (const auto& track : plan.ledger.tracks())
        if (track.id != *plan.protected_id && !comparison.contains(track.id))
            return std::unexpected(invalid_inventory);

    if (variants.empty() || variants.size() != required.scenarios.size())
        return std::unexpected(invalid_inventory);
    std::map<std::uint64_t, const RequiredTrajectory*> duties;
    for (const auto& duty : required.scenarios) {
        if (!duty.id || !duties.emplace(duty.id, &duty).second ||
            (duty.role != Role::candidate && duty.role != Role::dispersion &&
             duty.role != Role::reconstruction))
            return std::unexpected(invalid_inventory);
    }
    std::map<std::uint64_t, const trajectory::Ledger*> replacements;
    for (const auto& variant : variants) {
        const auto found = duties.find(variant.id);
        if (found == duties.end() || !replacements.emplace(variant.id, &variant.ledger).second)
            return std::unexpected(invalid_inventory);
        const auto& duty = *found->second;
        if (duty.ledger != variant.ledger.identity()) return std::unexpected(stale);
        if (!aligned(plan, variant.ledger)) return std::unexpected(misaligned);
        if (duty.role == Role::candidate) {
            if (duty.parent_id) return std::unexpected(invalid_parent);
        } else if (!duty.parent_id || !duties.contains(*duty.parent_id) ||
                   duties.at(*duty.parent_id)->role != Role::candidate)
            return std::unexpected(invalid_parent);
    }
    Campaign result{};
    result.manifest = digest::sha256(*manifest);
    auto baseline = screen_plan(plan, result.manifest, pairs_per_shard);
    if (!baseline) return error_of(baseline);
    result.nominal = std::move(*baseline);
    const bool sphere = schedule::detail::fixed_sphere(plan.volumes);
    result.scenarios.reserve(duties.size());
    std::map<std::uint64_t, std::size_t> position;
    for (const auto& [id, ledger] : replacements) {
        const Plan alternate{*ledger, plan.volumes, plan.volume_profile, plan.options,
                             plan.protected_id};
        auto study = screen_plan(alternate, result.manifest, pairs_per_shard);
        if (!study) return error_of(study);
        const auto& duty = *duties.at(id);
        position.emplace(id, result.scenarios.size());
        auto changes = compare(result.nominal, *study, sphere);
        result.scenarios.push_back(
            {id, duty.role, duty.parent_id, std::move(*study), std::move(changes), {}});
    }
    for (auto& scenario : result.scenarios) {
        if (!scenario.parent_id) continue;
        const auto& candidate = result.scenarios[position.at(*scenario.parent_id)];
        scenario.against_candidate = compare(candidate.study, scenario.study, sphere);
    }
    // Keep the original geometric timelines inspectable. A new solution cannot
    // prove a removal even when its discontinuous jump lies outside the visit.
    const auto collect = [&](std::uint64_t id, const trajectory::Ledger& ledger) {
        for (const auto& track : ledger.tracks())
            for (const auto& t : track.transitions) {
                if (t.epoch <= ledger.request().begin || t.epoch >= ledger.request().end) continue;
                if (t.compatible() || t.status == trajectory::Continuity::missing_covariance)
                    continue;
                result.interruptions.push_back({id, t});
            }
    };
    collect(0, plan.ledger);
    for (const auto& [id, ledger] : replacements)
        collect(id, *ledger);
    for (auto& scenario : result.scenarios) {
        const auto mark = [&](auto& changes, std::uint64_t original) {
            for (auto& change : changes)
                for (const auto& issue : result.interruptions)
                    if ((issue.scenario == scenario.id || issue.scenario == original) &&
                        (issue.transition.object == change.primary ||
                         issue.transition.object == change.secondary))
                        change.change = VisitChange::uncovered;
        };
        mark(scenario.changes, 0);
        if (scenario.parent_id) mark(scenario.against_candidate, *scenario.parent_id);
    }
    result.identity = identity(result);
    return result;
}

bool Campaign::complete() const noexcept {
    if (!interruptions.empty() || !nominal.classified() ||
        !orbital_fleet::detail::localized(nominal) || scenarios.empty() ||
        identity != rescreen::identity(*this))
        return false;
    for (const auto& scenario : scenarios) {
        if (!scenario.study.classified() || !orbital_fleet::detail::localized(scenario.study))
            return false;
        for (const auto* list : {&scenario.changes, &scenario.against_candidate})
            for (const auto& change : *list)
                if (change.change == VisitChange::ambiguous ||
                    change.change == VisitChange::uncovered)
                    return false;
    }
    return true;
}

std::expected<manifest::Change, BoundedFailure> current(const Campaign& campaign,
                                                        const manifest::Run& previous,
                                                        const manifest::Run& latest, Instant now) {
    const auto bytes = manifest::encode(previous);
    if (!bytes) return error_of(bytes);
    if (campaign.nominal.pairs.empty() || campaign.identity != identity(campaign) ||
        digest::sha256(*bytes) != campaign.manifest)
        return std::unexpected(BoundedError::stale);
    for (const auto& pair : campaign.nominal.pairs) {
        const auto& edges = pair.detail.boundaries;
        if (edges.size() < 2) return std::unexpected(BoundedError::invalid_inventory);
        const auto time = TcaWindow::between(edges.front().time, edges.back().time);
        if (!time) return std::unexpected(BoundedError::invalid_inventory);
        const auto status =
            manifest::check(previous, latest, {pair.primary, pair.secondary, *time}, now);
        if (!status) return error_of(status);
        if (*status != manifest::Change::current) return *status;
    }
    return manifest::Change::current;
}
} // namespace conjkit::rescreen
