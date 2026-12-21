/**
 * @file shards.cpp
 * @brief Hash typed fleet records and verify complete deterministic pair partitions.
 * @author Watson
 */
#include <conjkit/shards.hpp>
#include <conjkit/errors.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <map>
#include <utility>

namespace conjkit::shards {
namespace {
static_assert(sizeof(std::size_t) <= sizeof(std::uint64_t));

/// @brief Canonical encoding of typed fields independent of padding and byte order.
struct Writer {
    digest::Sha256 state; ///< Running SHA-256.

    /// @brief Start a versioned encoding in a separate digest domain.
    /// @param tag ASCII domain prefix including version.
    explicit Writer(std::string_view tag) { state.update(std::as_bytes(std::span(tag))); }
    /// @brief Append fixed-width digest bytes.
    /// @param hash Snapshot or dependency digest.
    void append(const digest::Hash& hash) { state.update(std::as_bytes(std::span(hash))); }
    /// @brief Encode one integer as eight big-endian bytes.
    /// @param value Unsigned field or enumeration code.
    void word(std::uint64_t value) {
        std::array<std::byte, 8> bytes{};
        for (std::size_t i = 0; i < 8; ++i)
            bytes[i] = static_cast<std::byte>((value >> (56 - 8 * i)) & 0xffu);
        state.update(bytes);
    }
    /// @brief Preserve all binary64 bits including signs of zero and NaN payloads.
    /// @param value Scalar in its declared unit.
    void number(double value) { word(std::bit_cast<std::uint64_t>(value)); }
    /// @brief Encode a triple in original axis order.
    /// @param values Position, velocity or dimensions in SI units.
    void triple(const Vec3& values) {
        for (double x : values)
            number(x);
    }
    /// @brief Append bounds of one closed time window.
    /// @param window Lower then upper offset in seconds.
    void times(screen::Window window) {
        number(window.begin_s);
        number(window.end_s);
    }
    /// @brief Append all diagnostics including explicit optional tags.
    /// @param row One non-outside pair-slab record.
    void record(const fleet::Record& row) {
        word(row.primary);
        word(row.secondary);
        word(row.slab);
        word(static_cast<std::uint64_t>(row.status));
        word(row.fault.has_value());
        if (row.fault) word(static_cast<std::uint64_t>(*row.fault));
        word(row.pass.has_value());
        if (row.pass) {
            const auto& p = *row.pass;
            number(p.tca_s);
            number(p.miss_m);
            word(p.plateau);
            word(static_cast<std::uint64_t>(p.contact));
            word(p.window.has_value());
            if (p.window) times(*p.window);
            times(p.closest_window);
        }
    }
    /// @brief Encode a coverage summary and its retained records.
    /// @param c Work counters for the encoded range.
    /// @param rows Non-outside records in canonical order.
    void summary(const index::Coverage& c, std::span<const fleet::Record> rows) {
        word(c.total);
        word(c.pruned);
        word(c.tested);
        word(c.outside);
        word(c.hits);
        word(c.unresolved);
        word(c.missing);
        word(c.faults);
        word(rows.size());
        for (const auto& row : rows)
            record(row);
    }
};

/// @brief Bind all ordered plan inputs and caller metadata.
/// @param plan Complete validated fleet plan.
/// @param context External revision identity.
/// @return Digest independent of dispatch width.
digest::Hash identity(const fleet::Plan& plan, const digest::Hash& context) {
    Writer out("conjkit.fleet.v1");
    out.append(context);
    out.word(plan.protected_id.value_or(0));
    out.word(plan.volume.index());
    if (const auto* s = std::get_if<screen::Sphere>(&plan.volume))
        out.number(s->radius_m);
    else if (const auto* b = std::get_if<screen::Box>(&plan.volume))
        out.triple(b->half_widths_m);
    else
        out.triple(std::get<screen::Ellipsoid>(plan.volume).semi_axes_m);
    out.word(plan.edges_s.size());
    for (double edge : plan.edges_s)
        out.number(edge);
    out.word(plan.tracks.size());
    for (const auto& t : plan.tracks) {
        out.word(t.id);
        for (const auto& slot : t.states) {
            out.word(slot.has_value());
            if (slot) {
                out.triple(slot->position_m);
                out.triple(slot->velocity_mps);
            }
        }
    }
    return out.state.finish();
}

/// @brief Sum counts for disjoint validated ranges of one checked inventory.
/// @param[in,out] total Counts for accepted work so far.
/// @param c Counts for the next range.
void accumulate(index::Coverage& total, const index::Coverage& c) {
    total.total += c.total;
    total.pruned += c.pruned;
    total.tested += c.tested;
    total.outside += c.outside;
    total.hits += c.hits;
    total.unresolved += c.unresolved;
    total.missing += c.missing;
    total.faults += c.faults;
}

/// @brief Validate one closed interval within a slab.
/// @param w Diagnostic time offsets in seconds.
/// @param h Positive finite slab duration in seconds.
/// @return True for finite ordered in-domain offsets.
bool valid(screen::Window w, double h) {
    return 0. <= w.begin_s && w.begin_s <= w.end_s && w.end_s <= h;
}

/// @brief Validate diagnostic structure before accepting a worker response.
/// @param row Non-outside row with validated pair and slab.
/// @param h Slab duration in seconds.
/// @return True if status, fault and geometry fields are mutually consistent.
bool valid(const fleet::Record& row, double h) {
    if (row.status == fleet::Status::gap) return !row.pass && !row.fault;
    if (row.status == fleet::Status::fault)
        return !row.pass && row.fault && *row.fault <= screen::Error::unsupported_environment;
    if (!row.pass || row.fault) return false;
    const auto& p = *row.pass;
    if (!((row.status == fleet::Status::hit && p.contact == screen::Contact::intersects) ||
          (row.status == fleet::Status::unresolved && p.contact == screen::Contact::unresolved)))
        return false;
    if (!p.window || !valid(*p.window, h) || !valid(p.closest_window, h) || !(p.miss_m >= 0.) ||
        !std::isfinite(p.miss_m))
        return false;
    if (p.plateau &&
        (p.tca_s != 0. || p.closest_window.begin_s != 0. || p.closest_window.end_s != h))
        return false;
    return p.closest_window.begin_s <= p.tca_s && p.tca_s <= p.closest_window.end_s;
}

/// @brief Prepare a digest including missing ranges and rejected work.
/// @param snapshot Original input digest.
/// @param report Reconciled results and diagnostics in ordinal order.
/// @return Content digest independent of the partition on a successful full join.
digest::Hash report_hash(const digest::Hash& snapshot, const Report& report) {
    Writer out("conjkit.report.v1");
    out.append(snapshot);
    out.word(report.required);
    out.summary(report.received, report.candidates);
    out.word(report.incomplete.size());
    for (const auto& gap : report.incomplete) {
        out.word(gap.begin_pair);
        out.word(gap.end_pair);
    }
    out.word(report.issues.size());
    for (const auto& issue : report.issues) {
        out.word(issue.ordinal);
        out.word(static_cast<std::uint64_t>(issue.reason));
    }
    return out.state.finish();
}
} // namespace

digest::Hash fingerprint(const Packet& packet) noexcept {
    Writer out("conjkit.packet.v1");
    out.append(packet.task.snapshot);
    out.word(packet.task.ordinal);
    out.word(packet.task.begin_pair);
    out.word(packet.task.end_pair);
    out.summary(packet.coverage, packet.candidates);
    return out.state.finish();
}

bool Report::reconciled() const noexcept {
    return required != 0 && received.total == required && issues.empty() && incomplete.empty();
}

bool Report::classified() const noexcept {
    return reconciled() && !received.faults && !received.missing && !received.unresolved;
}

/// @brief Copied data and an O(track count) lookup table for pair locations.
struct Inventory::Catalog {
    std::vector<double> edges;                                     ///< Shared grid in seconds.
    std::vector<std::vector<std::optional<CartesianState>>> slots; ///< Owned slab states or gaps.
    std::vector<fleet::Track> tracks;            ///< Ordered views into stable slot storage.
    std::map<std::uint64_t, std::size_t> offset; ///< Object ID to input offset.
    std::vector<std::size_t> prefix;  ///< First pair per primary for all-pairs traversal.
    screen::Volume volume;            ///< Fixed shape in meters.
    std::optional<std::size_t> focus; ///< Selected protected offset for single-primary queries.
    digest::Hash snapshot;            ///< Plan and context identity.
    std::size_t pairs;                ///< Complete requested pair count.
    std::size_t width;                ///< Maximum pairs in a job.
    std::size_t slabs;                ///< Closed intervals in each pair timeline.

    /// @brief Find the pair index if the oriented pair belongs to this inventory.
    /// @param row Worker record to locate.
    /// @return Absolute pair index, or no value for foreign or reversed pairs.
    std::optional<std::size_t> pair_index(const fleet::Record& row) const {
        auto a = offset.find(row.primary), b = offset.find(row.secondary);
        if (a == offset.end() || b == offset.end() || a == b) return {};
        const auto i = a->second, j = b->second;
        if (focus) {
            if (i != *focus) return {};
            return j - (j > *focus);
        }
        if (i >= j) return {};
        return prefix[i] + (j - i - 1);
    }

    /// @brief Check counts, ownership and monotone ordering without trusting sender sums.
    /// @param packet Response with already validated range and checksum.
    /// @return True for internally consistent retained work.
    bool consistent(const Packet& packet) const {
        const auto& c = packet.coverage;
        const auto& t = packet.task;
        if (c.total != (t.end_pair - t.begin_pair) * slabs || c.pruned > c.total ||
            c.tested != c.total - c.pruned || c.outside < c.pruned || c.outside > c.total ||
            packet.candidates.size() != c.total - c.outside)
            return false;
        index::Coverage actual{};
        std::size_t next = t.begin_pair * slabs;
        for (const auto& row : packet.candidates) {
            auto pair = pair_index(row);
            if (!pair || *pair >= t.end_pair || row.slab >= slabs) return false;
            const auto cursor = *pair * slabs + row.slab;
            if (cursor < next || !valid(row, edges[row.slab + 1] - edges[row.slab])) return false;
            next = cursor + 1;
            switch (row.status) {
            case fleet::Status::fault:
                ++actual.faults;
                break;
            case fleet::Status::gap:
                ++actual.missing;
                break;
            case fleet::Status::hit:
                ++actual.hits;
                break;
            case fleet::Status::unresolved:
                ++actual.unresolved;
                break;
            default:
                return false;
            }
        }
        return actual.faults == c.faults && actual.missing == c.missing && actual.hits == c.hits &&
               actual.unresolved == c.unresolved;
    }

    /// @brief Replay a validated range independently of spatial pruning.
    /// @param packet Structurally valid worker response.
    /// @return True when every retained row including all floating-point bits agrees.
    bool agrees(const Packet& packet) const {
        Writer expected("conjkit.replay.v1"), received("conjkit.replay.v1");
        // Validate two tracks at a time. Revalidating an unordered catalog on every
        // page would add a quadratic duplicate-ID check to each replay page.
        std::array<fleet::Record, 256> rows{};
        auto remaining = packet.task.begin_pair;
        std::size_t first = focus.value_or(0);
        if (!focus) {
            while (remaining >= tracks.size() - first - 1) {
                remaining -= tracks.size() - first - 1;
                ++first;
            }
        }
        std::size_t second = focus ? remaining + (remaining >= first) : first + 1 + remaining;
        for (auto pair = packet.task.begin_pair; pair < packet.task.end_pair; ++pair) {
            for (std::size_t start = 0; start < slabs;) {
                const auto count = std::min(slabs - start, rows.size());
                auto buffer = std::span(rows).first(count);
                std::array selected{tracks[first], tracks[second]};
                for (auto& track : selected)
                    track.states = track.states.subspan(start, count);
                const fleet::Plan plan{
                    std::span(edges).subspan(start, count + 1), selected, volume, {}};
                auto page = fleet::scan(plan, 0, buffer);
                if (!page || page->used != count) return false;
                for (auto& row : buffer) {
                    if (row.status == fleet::Status::outside) continue;
                    row.slab += start;
                    expected.record(row);
                }
                start += count;
            }
            ++second;
            if (focus && second == first) ++second;
            if (!focus && second == tracks.size()) second = ++first + 1;
        }
        for (const auto& row : packet.candidates)
            received.record(row);
        return received.state.finish() == expected.state.finish();
    }
};

Inventory::Inventory(std::shared_ptr<const Catalog> catalog) : catalog_(std::move(catalog)) {
}

std::expected<Inventory, Failure> Inventory::freeze(const fleet::Plan& plan, digest::Hash context,
                                                    std::size_t pairs_per_shard) {
    if (!pairs_per_shard) return std::unexpected(Error::invalid_width);
    if (context == digest::Hash{}) return std::unexpected(Error::missing_context);
    auto data = std::make_shared<Catalog>();
    // Validate an ID-sorted view once, preserving source orientation in the owned snapshot.
    data->tracks.assign(plan.tracks.begin(), plan.tracks.end());
    std::ranges::sort(data->tracks, {}, &fleet::Track::id);
    auto validation = plan;
    validation.tracks = data->tracks;
    fleet::Record probe{};
    auto page = fleet::scan(validation, 0, {&probe, 1});
    if (!page) return error_of(page);
    data->edges.assign(plan.edges_s.begin(), plan.edges_s.end());
    data->slabs = data->edges.size() - 1;
    data->pairs = page->total / data->slabs;
    data->width = pairs_per_shard;
    data->volume = plan.volume;
    data->snapshot = identity(plan, context);
    data->slots.resize(plan.tracks.size());
    std::size_t cursor = 0;
    for (std::size_t i = 0; i < plan.tracks.size(); ++i) {
        const auto& track = plan.tracks[i];
        data->offset.emplace(track.id, i);
        data->slots[i].assign(track.states.begin(), track.states.end());
        data->tracks[i] = {track.id, data->slots[i]};
        if (plan.protected_id == track.id) data->focus = i;
        if (!plan.protected_id) {
            data->prefix.push_back(cursor);
            cursor += plan.tracks.size() - i - 1;
        }
    }
    return Inventory(std::move(data));
}

std::size_t Inventory::size() const noexcept {
    return catalog_ ? 1 + (catalog_->pairs - 1) / catalog_->width : 0;
}

std::optional<Task> Inventory::task(std::size_t ordinal) const noexcept {
    if (ordinal >= size()) return {};
    const auto& c = *catalog_;
    const auto start = ordinal * c.width;
    return Task{c.snapshot, ordinal, start, start + std::min(c.width, c.pairs - start)};
}

std::expected<Packet, Failure> Inventory::execute(const Task& request) const {
    const auto assignment = task(request.ordinal);
    if (!assignment || request.snapshot != assignment->snapshot ||
        request.begin_pair != assignment->begin_pair || request.end_pair != assignment->end_pair)
        return std::unexpected(Error::invalid_task);
    const auto& c = *catalog_;
    Packet packet{request, {}, {}};
    std::vector<fleet::Track> group;
    // Slice the upper triangle into one-primary runs. Each run owns complete timelines.
    for (auto cursor = request.begin_pair; cursor < request.end_pair;) {
        auto primary = c.focus.value_or(0);
        std::size_t end = request.end_pair;
        if (!c.focus) {
            primary = static_cast<std::size_t>(std::ranges::upper_bound(c.prefix, cursor) -
                                               c.prefix.begin() - 1);
            end = std::min(end, c.prefix[primary + 1]);
        }
        group.clear();
        group.push_back(c.tracks[primary]);
        for (auto pair = cursor; pair < end; ++pair) {
            auto secondary =
                c.focus ? pair + (pair >= primary) : primary + 1 + (pair - c.prefix[primary]);
            group.push_back(c.tracks[secondary]);
        }
        auto run = index::scan({c.edges, group, c.volume, c.tracks[primary].id});
        if (!run) return error_of(run);
        accumulate(packet.coverage, run->coverage);
        std::ranges::sort(run->candidates, {}, [&](const auto& row) {
            return std::pair{c.offset.at(row.secondary), row.slab};
        });
        packet.candidates.insert(packet.candidates.end(), run->candidates.begin(),
                                 run->candidates.end());
        cursor = end;
    }
    packet.checksum = fingerprint(packet);
    return packet;
}

Report Inventory::join(std::span<const Packet> packets, Audit audit) const {
    Report report{};
    if (!catalog_) return report;
    const auto& c = *catalog_;
    report.required = c.pairs * c.slabs;
    std::vector<const Packet*> ordered;
    ordered.reserve(packets.size());
    for (const auto& packet : packets)
        ordered.push_back(&packet);
    std::ranges::sort(ordered, {}, [](const Packet* p) { return p->task.ordinal; });
    std::size_t next_ordinal = 0, covered_end = 0;
    for (std::size_t i = 0; i < ordered.size();) {
        const auto& packet = *ordered[i];
        const auto& request = packet.task;
        const auto ordinal = request.ordinal;
        const auto first = i++;
        while (i < ordered.size() && ordered[i]->task.ordinal == ordinal)
            ++i;
        const auto assigned = task(ordinal);
        if (!assigned) {
            report.issues.push_back({ordinal, Problem::unexpected});
            continue;
        }
        if (ordinal > next_ordinal) report.issues.push_back({next_ordinal, Problem::missing});
        next_ordinal = ordinal + 1;
        std::optional<Problem> failure;
        if (i - first > 1)
            failure = Problem::duplicate;
        else if (request.snapshot != c.snapshot)
            failure = Problem::stale;
        else if (request.begin_pair != assigned->begin_pair ||
                 request.end_pair != assigned->end_pair)
            failure = Problem::wrong_range;
        else if (packet.checksum != fingerprint(packet))
            failure = Problem::corrupt;
        else if (!c.consistent(packet))
            failure = Problem::invalid_content;
        else if (audit != Audit::integrity && !c.agrees(packet))
            failure = Problem::disagreement;
        if (failure) {
            report.issues.push_back({ordinal, *failure});
            continue;
        }
        if (covered_end < request.begin_pair)
            report.incomplete.push_back({covered_end, request.begin_pair});
        covered_end = request.end_pair;
        accumulate(report.received, packet.coverage);
        report.candidates.insert(report.candidates.end(), packet.candidates.begin(),
                                 packet.candidates.end());
    }
    if (next_ordinal < size()) {
        report.issues.push_back({next_ordinal, Problem::missing});
        std::ranges::sort(report.issues, {}, &Issue::ordinal);
    }
    if (covered_end < c.pairs) report.incomplete.push_back({covered_end, c.pairs});
    report.checksum = report_hash(c.snapshot, report);
    return report;
}
} // namespace conjkit::shards
