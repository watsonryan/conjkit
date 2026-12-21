/**
 * @file orbital_shards.cpp
 * @brief Verify bounded full-pair packets with structural checks and independent exhaustive replay.
 * @author Watson
 */
#include <conjkit/orbital_shards.hpp>
#include "screening/fleet/orbital_inventory.hpp"

#include <algorithm>
#include <cmath>
#include <map>

namespace conjkit::shards {
namespace {
using orbital_fleet::detail::Writer;

/// @brief Include every count so altered work totals cannot inherit a checksum.
/// @param[in,out] out Canonical record stream.
/// @param c Plan coverage in pair-slab units.
void summary(auto& out, const index::Coverage& c) {
    for (auto n :
         {c.total, c.pruned, c.tested, c.outside, c.hits, c.unresolved, c.missing, c.faults})
        out.word(n);
}

/// @brief Encode all diagnostics for one complete timeline.
/// @param[in,out] out Canonical record stream.
/// @param s Whole-pair study.
void geometry(auto& out, const schedule::Study& s) {
    for (auto count : {s.unavailable, s.uncertain_contact, s.uncertain_trend, s.limited})
        out.word(count);
    out.word(s.slabs.size());
    for (const auto& slab : s.slabs) {
        out.word(slab.status);
        out.word(slab.first_cell);
        out.word(slab.count);
        out.word(slab.nodes);
        out.word(bool(slab.exclusion));
        if (slab.exclusion) {
            const auto& proof = *slab.exclusion;
            out.word(proof.axis);
            out.word(proof.negative);
            out.number(proof.position_error_m);
            out.number(proof.lower_m);
            out.number(proof.radius_m);
            out.number(proof.margin_m);
        }
    }
    out.word(s.boundaries.size());
    for (const auto& edge : s.boundaries) {
        out.word(edge.time.tai_ns);
        out.word(edge.impulse);
        for (const auto& side : {edge.before, edge.after}) {
            out.word(bool(side));
            if (side) out.word(*side);
        }
        out.word(bool(edge.owner));
        if (edge.owner) out.word(*edge.owner);
    }
    out.word(s.cells.size());
    for (const auto& cell : s.cells) {
        out.word(cell.slab);
        out.number(cell.begin_fraction);
        out.number(cell.end_fraction);
        out.word(cell.occupancy);
        out.word(cell.trend);
        out.word(cell.stop);
    }
    out.word(s.visits.size());
    for (const auto& visit : s.visits) {
        out.word(visit.first_cell);
        out.word(visit.end_cell);
        out.word(visit.confirmed);
    }
    out.word(s.stationary.size());
    for (const auto& range : s.stationary) {
        out.word(range.first_cell);
        out.word(range.end_cell);
    }
}

/// @brief Bind ordered roles, source keys, slab statuses and every visit.
/// @param[in,out] out Canonical output.
/// @param study Accepted whole-pair studies in ascending order.
void audit_record(auto& out, const orbital_fleet::Study& study) {
    out.append(study.snapshot);
    out.append(study.ledger);
    out.append(study.volume_profile);
    out.word(study.frame);
    summary(out, study.coverage);
    out.word(study.pairs.size());
    for (const auto& pair : study.pairs) {
        out.word(pair.primary);
        out.word(pair.secondary);
        out.append(pair.primary_source);
        out.append(pair.secondary_source);
        out.word(pair.records.size());
        for (const auto& r : pair.records) {
            out.word(r.primary_segment);
            out.word(r.secondary_segment);
            out.word(r.primary_status);
            out.word(r.secondary_status);
            out.word(r.primary_bounded);
            out.word(r.secondary_bounded);
            out.word(r.status);
        }
        geometry(out, pair.detail);
    }
}

/// @brief Increment a validated batch of pair-slab counters.
/// @param[in,out] total Accumulated prior work.
/// @param next Work being added.
void accumulate(index::Coverage& total, const index::Coverage& next) {
    total.total += next.total;
    total.pruned += next.pruned;
    total.tested += next.tested;
    total.outside += next.outside;
    total.hits += next.hits;
    total.unresolved += next.unresolved;
    total.missing += next.missing;
    total.faults += next.faults;
}

/// @brief Reject malformed numerical exclusion evidence.
/// @param e Supplied sufficient bound on one signed component.
/// @return True for finite positive support and a conservative positive difference.
bool valid(const schedule::Exclusion& e) {
    return e.axis < 3 && e.position_error_m >= 0. && std::isfinite(e.position_error_m) &&
           std::isfinite(e.lower_m) && e.radius_m > 0. && e.margin_m > 0. &&
           e.margin_m <= e.lower_m - e.radius_m;
}

/// @brief Verify all dyadic partition slices and recalculate the cell counters.
/// @param s Worker-supplied schedule.
/// @param edges Exact required TAI boundaries.
/// @param options Frozen numerical work policy.
/// @return True if the reported unavailable and uncertain work agrees with the partitions.
bool partitioned(const schedule::Study& s, std::span<const Instant> edges,
                 screen::RefinementOptions options) {
    using enum screen::Occupancy;
    if (s.boundaries.size() != edges.size() || s.slabs.size() != edges.size() - 1) return false;
    std::size_t next = 0, unavailable = 0, uncertain = 0, trend = 0, limited = 0;
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const auto& edge = s.boundaries[i];
        if (edge.time != edges[i]) return false;
        for (auto side : {edge.before, edge.after})
            if (side && *side > inside) return false;
        std::optional<std::size_t> owner;
        if (edge.before && *edge.before != outside)
            owner = i - 1;
        else if (edge.after && *edge.after != outside)
            owner = i;
        if (edge.owner != owner || (i == 0 && edge.before) || (i == s.slabs.size() && edge.after))
            return false;
        if (i == s.slabs.size()) break;
        const auto& slab = s.slabs[i];
        const auto ready = slab.status == schedule::Status::analyzed;
        if (slab.status > schedule::Status::analyzed || slab.first_cell != next ||
            slab.count > s.cells.size() - next || slab.nodes > options.max_nodes ||
            bool(edge.after) != ready || bool(s.boundaries[i + 1].before) != ready)
            return false;
        if (!ready) {
            if (slab.count || slab.exclusion) return false;
            ++unavailable;
            continue;
        }
        if (!slab.count) return false;
        if (slab.exclusion) {
            if (!valid(*slab.exclusion) || slab.nodes || slab.count != 1 || edge.after != outside ||
                s.boundaries[i + 1].before != outside)
                return false;
        } else if (slab.nodes != 2 * slab.count - 1)
            return false;
        double start = 0.;
        for (std::size_t j = 0; j < slab.count; ++j) {
            const auto& cell = s.cells[next++];
            if (cell.slab != i || cell.begin_fraction != start ||
                !(cell.end_fraction > start && cell.end_fraction <= 1.) ||
                cell.occupancy > inside || cell.trend > screen::RangeTrend::plateau ||
                cell.stop > schedule::Stop::excluded ||
                (cell.stop == schedule::Stop::excluded) != bool(slab.exclusion) ||
                (slab.exclusion && cell.occupancy != outside))
                return false;
            uncertain += cell.occupancy == unresolved;
            trend += cell.trend == screen::RangeTrend::possible_stationary;
            limited +=
                cell.stop == schedule::Stop::node_limit || cell.stop == schedule::Stop::depth_limit;
            start = cell.end_fraction;
        }
        if (start != 1.) return false;
    }
    return next == s.cells.size() && unavailable == s.unavailable &&
           uncertain == s.uncertain_contact && trend == s.uncertain_trend && limited == s.limited;
}

/// @brief Check that the visit and stationarity ranges cover exactly the retained cells.
/// @param s Schedule with validated cell indices.
/// @return True for ordered nonempty ranges with correct confirmation flags.
bool ranges(const schedule::Study& s) {
    using enum screen::Occupancy;
    auto check = [&](const auto& groups, bool visits) {
        std::size_t next = 0;
        for (const auto& group : groups) {
            if (group.first_cell < next || group.end_cell <= group.first_cell ||
                group.end_cell > s.cells.size())
                return false;
            bool confirmed = false;
            for (auto i = group.first_cell; i < group.end_cell; ++i) {
                const auto& c = s.cells[i];
                confirmed |= c.occupancy == inside ||
                             (c.begin_fraction == 0 && s.boundaries[c.slab].after == inside) ||
                             (c.end_fraction == 1 && s.boundaries[c.slab + 1].before == inside);
            }
            if constexpr (requires { group.confirmed; })
                if (group.confirmed != confirmed) return false;
            next = group.end_cell;
        }
        next = 0;
        for (std::size_t i = 0; i < s.cells.size(); ++i) {
            while (next < groups.size() && groups[next].end_cell <= i)
                ++next;
            const auto& c = s.cells[i];
            const bool keep = visits ? c.occupancy != outside
                                     : c.trend == screen::RangeTrend::possible_stationary ||
                                           c.trend == screen::RangeTrend::plateau;
            if (keep != (next < groups.size() && groups[next].first_cell <= i)) return false;
        }
        return true;
    };
    return check(s.visits, true) && check(s.stationary, false);
}

/// @brief Adapt a preflight or traversal error without losing the failure category.
/// @param error Geometric plan failure.
/// @return Worker error of the same category.
BoundedFailure failure(const orbital_fleet::Failure& error) {
    return std::visit([](auto e) -> BoundedFailure { return e; }, error);
}
/// @brief Binary sink for retaining the canonical packet stream.
struct Bytes {
    std::string payload; ///< Encoded packet fields.
    /// @brief Preserve all bytes in sequence, including zeros.
    /// @param bytes Next field in the stream.
    void update(std::span<const std::byte> bytes) {
        payload.append(reinterpret_cast<const char*>(bytes.data()), bytes.size());
    }
};

/// @brief Serialize a worker packet once into either a digest or a byte stream.
/// @tparam Stream Destination of the canonical bytes.
/// @param packet Worker packet without its checksum.
/// @return Completed stream.
template <class Stream> Stream encode(const BoundedPacket& packet) {
    orbital_fleet::detail::Encoder<Stream> out("conjkit.orbital-shards.packet.v1");
    out.append(packet.task.snapshot);
    out.word(packet.task.ordinal);
    out.word(packet.task.begin_pair);
    out.word(packet.task.end_pair);
    audit_record(out, packet.study);
    return std::move(out.state);
}
/// @brief Hash both accepted work and the exact failure inventory.
/// @param result Current coordinator state.
/// @return Deterministic digest of all fields except the checksum.
digest::Hash report_digest(const BoundedReport& result) noexcept {
    Writer out("conjkit.orbital-shards.report.v1");
    out.append(result.snapshot);
    out.append(result.context);
    out.word(result.audit);
    out.word(result.required);
    audit_record(out, result.study);
    out.word(result.incomplete.size());
    for (const auto& gap : result.incomplete) {
        out.word(gap.begin_pair);
        out.word(gap.end_pair);
    }
    out.word(result.issues.size());
    for (const auto& issue : result.issues) {
        out.word(issue.ordinal);
        out.word(issue.reason);
    }
    return out.state.finish();
}
} // namespace

digest::Hash fingerprint(const BoundedPacket& packet) noexcept {
    return encode<digest::Sha256>(packet).finish();
}

std::string canonical(const BoundedPacket& packet) {
    return encode<Bytes>(packet).payload;
}

/// @brief Self-contained, immutable data used by workers and coordinator.
struct BoundedInventory::Catalog {
    trajectory::Ledger ledger; ///< Immutable normalized product inventory.
    std::vector<std::optional<schedule::Sweep>> volumes; ///< Owned shape profile.
    digest::Hash profile;                                ///< Version of the screening assumptions.
    screen::RefinementOptions options;                   ///< Frozen work and precision limits.
    std::optional<std::uint64_t> protected_id;           ///< Optional protected primary.
    orbital_fleet::detail::Inventory order; ///< Validated pair and snapshot information.
    std::size_t width;                      ///< Full timelines assigned to each job.
    digest::Hash context;                   ///< External manifest hash.
    digest::Hash snapshot;                  ///< Job context and partition identity.

    /// @return Borrowed query over stable storage.
    orbital_fleet::Plan plan() const { return {ledger, volumes, profile, options, protected_id}; }

    /// @brief Check source identity and recalculate output counters from all retained work.
    /// @param packet Response with a verified task and checksum.
    /// @return True when no structural omission or malformed partition is visible.
    bool consistent(const BoundedPacket& packet) const {
        const auto& study = packet.study;
        if (study.snapshot != order.snapshot || study.ledger != ledger.identity() ||
            study.volume_profile != profile || study.frame != ledger.request().frame ||
            study.pairs.size() != packet.task.end_pair - packet.task.begin_pair)
            return false;
        const auto tracks = ledger.tracks();
        index::Coverage counts{};
        auto ordinal = packet.task.begin_pair;
        for (const auto& pair : study.pairs) {
            const auto [i, j] = orbital_fleet::detail::locate(order, tracks.size(), ordinal++);
            const auto& a = tracks[i];
            const auto& b = tracks[j];
            if (pair.primary != a.id || pair.secondary != b.id ||
                pair.primary_source != a.provenance || pair.secondary_source != b.provenance ||
                pair.records.size() != volumes.size() ||
                !partitioned(pair.detail, ledger.edges(), options) || !ranges(pair.detail))
                return false;
            for (std::size_t k = 0; k < volumes.size(); ++k) {
                const auto& r = pair.records[k];
                const auto& x = a.arcs[k];
                const auto& y = b.arcs[k];
                const auto& slab = pair.detail.slabs[k];
                if (r.primary_segment != x.segment || r.secondary_segment != y.segment ||
                    r.primary_status != x.status || r.secondary_status != y.status ||
                    r.primary_bounded != bool(x.error) || r.secondary_bounded != bool(y.error) ||
                    pair.detail.boundaries[k].impulse != (x.impulse_at_start || y.impulse_at_start))
                    return false;
                using enum fleet::Status;
                if (r.status < gap || r.status > outside ||
                    (slab.status == schedule::Status::analyzed) !=
                        (r.status != gap && r.status != fault) ||
                    (slab.exclusion && r.status != outside))
                    return false;
                ++counts.total;
                counts.pruned += bool(slab.exclusion);
                counts.tested += !slab.exclusion;
                counts.outside += r.status == outside;
                counts.hits += r.status == hit;
                counts.missing += r.status == gap;
                counts.unresolved += r.status == unresolved;
                counts.faults += r.status == fault;
            }
        }
        const auto& v = study.coverage;
        return counts.total == v.total && counts.pruned == v.pruned && counts.tested == v.tested &&
               counts.outside == v.outside && counts.hits == v.hits &&
               counts.missing == v.missing && counts.unresolved == v.unresolved &&
               counts.faults == v.faults;
    }

    /// @brief Rebuild every response field and independently refine even the pruned slabs.
    /// @param packet Structurally consistent worker response.
    /// @return True for exact indexed reproduction and exhaustive agreement on dispositions.
    bool agrees(const BoundedPacket& packet) const {
        const auto task = packet.task;
        auto replay = orbital_fleet::detail::range(plan(), order, task.begin_pair, task.end_pair,
                                                   orbital_fleet::Mode::indexed);
        if (!replay || fingerprint(BoundedPacket{task, std::move(*replay), {}}) != packet.checksum)
            return false;
        const auto exhaustive = orbital_fleet::detail::range(
            plan(), order, task.begin_pair, task.end_pair, orbital_fleet::Mode::exhaustive);
        if (!exhaustive) return false;
        for (std::size_t p = 0; p < exhaustive->pairs.size(); ++p)
            for (std::size_t s = 0; s < volumes.size(); ++s)
                if (packet.study.pairs[p].records[s].status !=
                    exhaustive->pairs[p].records[s].status)
                    return false;
        return true;
    }
};

BoundedInventory::BoundedInventory(std::shared_ptr<const Catalog> catalog)
    : catalog_(std::move(catalog)) {
}

std::expected<BoundedInventory, BoundedFailure>
Inventory::freeze(const orbital_fleet::Plan& plan, digest::Hash context, std::size_t width) {
    if (context == digest::Hash{}) return std::unexpected(Error::missing_context);
    if (!width) return std::unexpected(Error::invalid_width);
    const auto order = orbital_fleet::detail::inventory(plan);
    if (!order) return std::unexpected(failure(order.error()));
    Writer hash("conjkit.orbital-shards.inventory.v1");
    hash.append(context);
    hash.append(order->snapshot);
    hash.word(width);
    return BoundedInventory(std::make_shared<BoundedInventory::Catalog>(
        BoundedInventory::Catalog{plan.ledger,
                                  {plan.volumes.begin(), plan.volumes.end()},
                                  plan.volume_profile,
                                  plan.options,
                                  plan.protected_id,
                                  *order,
                                  width,
                                  context,
                                  hash.state.finish()}));
}

std::size_t BoundedInventory::size() const noexcept {
    return catalog_ ? 1 + (catalog_->order.pairs - 1) / catalog_->width : 0;
}

std::optional<Task> BoundedInventory::task(std::size_t ordinal) const noexcept {
    if (ordinal >= size()) return {};
    const auto& c = *catalog_;
    const auto first = ordinal * c.width;
    return Task{c.snapshot, ordinal, first, first + std::min(c.order.pairs - first, c.width)};
}

std::expected<BoundedPacket, BoundedFailure> BoundedInventory::execute(const Task& request) const {
    const auto assigned = task(request.ordinal);
    if (!assigned || assigned->snapshot != request.snapshot ||
        assigned->begin_pair != request.begin_pair || assigned->end_pair != request.end_pair)
        return std::unexpected(Error::invalid_task);
    const auto& c = *catalog_;
    auto study = orbital_fleet::detail::range(c.plan(), c.order, request.begin_pair,
                                              request.end_pair, orbital_fleet::Mode::indexed);
    if (!study) return std::unexpected(failure(study.error()));
    BoundedPacket packet{request, std::move(*study), {}};
    packet.checksum = fingerprint(packet);
    return packet;
}

BoundedReport BoundedInventory::join(std::span<const BoundedPacket> packets, Audit audit) const {
    BoundedReport result{};
    if (!catalog_) return result;
    const auto& c = *catalog_;
    result.snapshot = c.snapshot;
    result.context = c.context;
    result.required = c.order.pairs * c.volumes.size();
    result.audit = audit;
    result.study = {
        c.order.snapshot, c.ledger.identity(), c.profile, c.ledger.request().frame, {}, {}};
    // Null marks a duplicate ordinal. Every claimant for that ordinal is rejected.
    std::map<std::size_t, const BoundedPacket*> incoming;
    for (const auto& packet : packets) {
        const auto [it, first] = incoming.emplace(packet.task.ordinal, &packet);
        if (!first) it->second = nullptr;
    }
    std::size_t next = 0, end = 0;
    for (const auto& [ordinal, packet] : incoming) {
        const auto request = task(ordinal);
        if (!request) {
            result.issues.push_back({ordinal, Problem::unexpected});
            continue;
        }
        if (ordinal > next) result.issues.push_back({next, Problem::missing});
        next = ordinal + 1;
        std::optional<Problem> problem;
        if (!packet)
            problem = Problem::duplicate;
        else if (packet->task.snapshot != request->snapshot)
            problem = Problem::stale;
        else if (packet->task.begin_pair != request->begin_pair ||
                 packet->task.end_pair != request->end_pair)
            problem = Problem::wrong_range;
        else if (packet->checksum != fingerprint(*packet))
            problem = Problem::corrupt;
        else if (!c.consistent(*packet) ||
                 (audit != Audit::integrity && audit != Audit::exhaustive))
            problem = Problem::invalid_content;
        else if (audit == Audit::exhaustive && !c.agrees(*packet))
            problem = Problem::disagreement;
        if (problem) {
            result.issues.push_back({ordinal, *problem});
            continue;
        }
        if (end < request->begin_pair) result.incomplete.push_back({end, request->begin_pair});
        end = request->end_pair;
        accumulate(result.study.coverage, packet->study.coverage);
        const auto& accepted = packet->study.pairs;
        result.study.pairs.insert(result.study.pairs.end(), accepted.begin(), accepted.end());
    }
    if (next < size()) {
        result.issues.push_back({next, Problem::missing});
        std::ranges::sort(result.issues, {}, &Issue::ordinal);
    }
    if (end < c.order.pairs) result.incomplete.push_back({end, c.order.pairs});
    result.checksum = report_digest(result);
    return result;
}

digest::Hash study_identity(const orbital_fleet::Study& study) noexcept {
    Writer out("conjkit.orbital-shards.study.v1");
    audit_record(out, study);
    return out.state.finish();
}

bool matches(const BoundedReport& report, digest::Hash context,
             const orbital_fleet::Study& study) noexcept {
    return report.qualified() && context == report.context &&
           study_identity(report.study) == study_identity(study);
}

bool BoundedReport::reconciled() const noexcept {
    return required && checksum == report_digest(*this) && study.coverage.total == required &&
           incomplete.empty() && issues.empty();
}
bool BoundedReport::classified() const noexcept {
    return reconciled() && study.classified();
}
bool BoundedReport::qualified() const noexcept {
    return audit == Audit::exhaustive && classified() && orbital_fleet::detail::localized(study);
}
} // namespace conjkit::shards
