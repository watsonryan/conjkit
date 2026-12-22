/**
 * @file fleet_minima.cpp
 * @brief Search overlapping trajectory intervals using a spatial hierarchy per time tile.
 * @author Watson
 */
#include <conjkit/fleet_minima.hpp>
#include "local_minima.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <ranges>
#include <tuple>
#include <utility>

namespace conjkit::pair_screen {
Minima minima(const trajectory::Ledger& ledger, const Request& request) {
    return detail::fleet_minima(ledger, request);
}

Minima minima(std::span<const Instant> edges, std::span<const trajectory::Arc> primary,
              std::span<const trajectory::Arc> secondary, const Request& request,
              std::optional<std::size_t> owned) {
    return detail::fleet_minima(edges, primary, secondary, request, owned);
}
} // namespace conjkit::pair_screen

namespace conjkit::fleet_minima {
std::optional<double> Source::enclosing_radius() const noexcept {
    if (!box_m) return 0.;
    const auto& box = *box_m;
    for (double width : box)
        if (!(width > 0.) || !std::isfinite(width)) return {};
    const auto radius =
        std::nextafter(std::hypot(box[0], box[1], box[2]), relative_roundoff::infinity);
    if (!std::isfinite(radius) || !std::isfinite(bound_m) || bound_m < 0.) return {};
    return std::max(radius, bound_m);
}

namespace {
using Arc = trajectory::Arc; ///< Original state and covariance stencils.

/// @brief Check contact against each screen before spatial pruning, in linear time.
/// @details In roster order each source is a secondary to earlier primaries. Walking in
/// reverse checks the other object's box with the same physical radii. Only the largest
/// peer and the largest outside that peer's group can determine the required clearance.
/// @param request Shared sphere or per-source boxes and default radii.
/// @param roster Sources in the same order used by refine().
/// @return True when every eligible pair fits the sphere or each applicable box.
bool covers_contact(const Request& request, std::span<const Source> roster) {
    const auto primary = request.pair.primary.value_or(HardBodyRadius{}).meters;
    const auto secondary = request.pair.secondary.value_or(HardBodyRadius{}).meters;
    const auto covered = [&](auto order, double peer_default, double own_default) {
        // Unknown radii contribute zero. A negative maximum means no eligible peer.
        double largest = -1., other = -1.;
        std::optional<std::size_t> group;
        for (const auto& source : order) {
            const bool same = source.group && source.group == group;
            const double peer = same ? other : largest;
            if (peer >= 0. && (!request.volumes || source.box_m)) {
                const double limit = request.volumes ? std::ranges::min(*source.box_m)
                                                     : request.pair.sphere.radius_m;
                if (source.radius_m.value_or(own_default) + peer > limit) return false;
            }
            const double radius = source.radius_m.value_or(peer_default);
            if (radius > largest) {
                if (!same) other = largest;
                largest = radius;
                group = source.group;
            } else if (!same) {
                other = std::max(other, radius);
            }
        }
        return true;
    };
    return covered(roster, primary, secondary) &&
           (!request.volumes || covered(roster | std::views::reverse, secondary, primary));
}

/// @brief Outward-rounded Cartesian hull and context for a group of supported arcs.
struct Bounds {
    Vec3 low{};      ///< Lower inertial bounds of all controls in meters.
    Vec3 high{};     ///< Upper inertial bounds of all controls in meters.
    Instant first{}; ///< Earliest start.
    Instant last{};  ///< Latest stop.
    double radius{}; ///< Largest enclosing search radius in meters.
};

/// @brief Original time grid and arc index, retained through spatial partitioning.
struct Entry {
    Bounds bounds;      ///< Envelope of one original arc.
    const Slice* track; ///< Source trajectory, including the neighboring stencils.
    std::size_t index;  ///< Lower edge of this arc.
};

/// @brief Preorder binary tree. The left child immediately follows the parent.
struct Node {
    Bounds bounds;       ///< Union of all descendant envelopes.
    std::size_t first;   ///< Index of the first entry.
    std::size_t count;   ///< Number of contiguous entries.
    std::size_t right{}; ///< Right child or zero for a terminal node.
};

/// @brief Bound the original Bézier hull without assuming synchronous epochs across objects.
/// @param track Source with the original time edges.
/// @param i Index of a supported arc.
/// @param radius Enclosing sphere for the object's search volume.
/// @return Outward-rounded bounds, or no value for malformed or overflowing controls.
std::optional<Bounds> envelope(const Slice& track, std::size_t i, double radius) {
    const auto& arc = track.arcs[i];
    if (!(arc.control_roundoff_m >= 0.)) return {};
    Bounds b{arc.control_m.front(), arc.control_m.front(), track.edges[i], track.edges[i + 1],
             radius};
    for (unsigned k = 0; k < 3; ++k) {
        for (const auto& x : arc.control_m) {
            if (!std::isfinite(x[k])) return {};
            b.low[k] = std::min(b.low[k], x[k]);
            b.high[k] = std::max(b.high[k], x[k]);
        }
        b.low[k] = std::nextafter(b.low[k] - arc.control_roundoff_m, -relative_roundoff::infinity);
        b.high[k] = std::nextafter(b.high[k] + arc.control_roundoff_m, relative_roundoff::infinity);
        if (!std::isfinite(b.low[k]) || !std::isfinite(b.high[k])) return {};
    }
    return b;
}

/// @brief Partition by the median center along the widest Cartesian axis.
/// @param[in,out] entries Arc references permuted into contiguous subtrees.
/// @param[in,out] nodes Flat preorder storage shared by all queries.
/// @param first First included entry.
/// @param count Number of entries in this subtree.
/// @return Root node index.
std::size_t build(std::span<Entry> entries, std::vector<Node>& nodes, std::size_t first,
                  std::size_t count) {
    auto group = entries.subspan(first, count);
    auto b = group.front().bounds;
    for (const auto& item : group.subspan(1)) {
        const auto& x = item.bounds;
        for (unsigned k = 0; k < 3; ++k) {
            b.low[k] = std::min(b.low[k], x.low[k]);
            b.high[k] = std::max(b.high[k], x.high[k]);
        }
        b.first = std::min(b.first, x.first);
        b.last = std::max(b.last, x.last);
        b.radius = std::max(b.radius, x.radius);
    }
    const auto index = nodes.size();
    nodes.push_back({b, first, count});
    if (count <= 8) return index;
    unsigned axis = 0;
    for (unsigned k = 1; k < 3; ++k)
        if (b.high[k] - b.low[k] > b.high[axis] - b.low[axis]) axis = k;
    const auto center = [axis](const Entry& e) {
        return std::midpoint(e.bounds.low[axis], e.bounds.high[axis]);
    };
    const auto half = count / 2;
    std::ranges::nth_element(group, group.begin() + half, {}, center);
    build(entries, nodes, first, half);
    const auto right = build(entries, nodes, first + half, count - half);
    nodes[index].right = right;
    return index;
}

/// @brief The later start owns an overlap. Test the containing time and three position axes.
/// @param query Arc whose start falls inside the current tile.
/// @param other Candidate node or arc.
/// @return True if overlap remains possible.
bool candidate(const Bounds& query, const Bounds& other) {
    if (other.first > query.first || other.last <= query.first) return false;
    const double d = std::max(query.radius, other.radius);
    for (unsigned k = 0; k < 3; ++k)
        if (query.low[k] - other.high[k] > d || other.low[k] - query.high[k] > d) return false;
    return true;
}

/// @brief Order issues as their published records order, field by field.
/// @details Each field ends with a quotation mark, as it does in the serialized record, so a
/// retained sample matches the one a report would keep after sorting its text.
/// @param issue Unresolved overlap.
/// @return Sort key covering the interval, both designators and the reason.
std::string key(const Issue& issue) {
    std::string text = std::to_string(issue.begin.tai_ns);
    text += '"';
    text += std::to_string(issue.end.tai_ns);
    text += '"';
    for (const auto& id : issue.ids) {
        text += id;
        text += '"';
    }
    text += pair_screen::reason_name(issue.reason);
    text += '"';
    return text;
}

/// @brief Preserve a deterministic sample of interval diagnostics, bounded per batch.
/// @param[in,out] rows Retained issues in key order.
/// @param row One unresolved overlap.
/// @param limit Largest retained sample.
void remember(std::vector<Issue>& rows, Issue row, std::size_t limit) {
    if (!limit) return;
    const auto order = key(row);
    if (rows.size() == limit && order >= key(rows.back())) return;
    const auto place = std::ranges::lower_bound(rows, order, {}, key);
    rows.insert(place, std::move(row));
    if (rows.size() > limit) rows.pop_back();
}

/// @brief Intersect one central pair of arcs and its immediate left and right neighbors.
/// @details At a shared knot the interval beginning there owns the event. The last interval
/// also includes a stationary stop when the two products have no further common support.
/// @param request Requested local Pc method and physical assumptions.
/// @param roster Sources in path order.
/// @param a First object in path order.
/// @param b Second object in path order.
/// @param[in,out] batch Thread-local results and coverage diagnostics.
void refine(const Request& request, std::span<const Source> roster, const Entry& a, const Entry& b,
            Batch& batch) {
    const auto& x = *a.track;
    const auto& y = *b.track;
    const auto& p = roster[x.source];
    const auto& q = roster[y.source];
    const bool boxes = request.volumes;
    if ((p.group && p.group == q.group) || (boxes && !p.box_m && !q.box_m)) return;
    auto pair = request.pair;
    if (boxes) pair.sphere.radius_m = std::max(a.bounds.radius, b.bounds.radius);
    if (p.radius_m) pair.primary = HardBodyRadius{*p.radius_m};
    if (q.radius_m) pair.secondary = HardBodyRadius{*q.radius_m};
    const auto lo = std::max(a.bounds.first, b.bounds.first);
    const auto hi = std::min(a.bounds.last, b.bounds.last);
    const auto i = a.index, j = b.index;
    std::array<Instant, 4> edges{};
    std::array<Arc, 3> primary, secondary;
    std::size_t n{};
    const auto append = [&](std::size_t u, std::size_t v) {
        edges[n] = std::max(x.edges[u], y.edges[v]);
        primary[n] = x.arcs[u];
        secondary[n] = y.arcs[v];
        edges[++n] = std::min(x.edges[u + 1], y.edges[v + 1]);
    };
    if (lo > x.edges.front() && lo > y.edges.front())
        append(i - (lo == x.edges[i]), j - (lo == y.edges[j]));
    const auto core = n;
    append(i, j);
    if (hi < x.edges.back() && hi < y.edges.back())
        append(i + (hi == x.edges[i + 1]), j + (hi == y.edges[j + 1]));
    ++batch.refined;
    const auto result =
        pair_screen::minima(std::span{edges}.first(n + 1), std::span{primary}.first(n),
                            std::span{secondary}.first(n), pair, core);
    pair_screen::Reason issue{};
    if (!result.gaps.empty()) issue = result.gaps.front().reason;
    for (const auto& e : result.events) {
        std::array<bool, 2> criteria{!boxes, !boxes};
        if (boxes) {
            for (unsigned side = 0; side < 2; ++side) {
                const auto& box = side ? q.box_m : p.box_m;
                if (!box) continue;
                if (!e.rtn_m[side]) {
                    issue = pair_screen::Reason::undefined_rtn;
                    continue;
                }
                criteria[side] = true;
                for (unsigned k = 0; k < 3; ++k)
                    if (std::abs((*e.rtn_m[side])[k]) > (*box)[k]) criteria[side] = false;
            }
        }
        if (criteria[0] || criteria[1])
            batch.events.push_back(
                {{p.id, q.id},
                 {p.file, q.file},
                 criteria,
                 e.tca,
                 e.miss_m,
                 e.speed_mps,
                 e.pc,
                 e.pc_reason,
                 e.states,
                 e.covariances,
                 pair.primary && pair.secondary
                     ? std::optional{pair.primary->meters + pair.secondary->meters}
                     : std::nullopt,
                 e.covariance_audit});
    }
    if (issue != pair_screen::Reason::none) {
        ++batch.unresolved;
        remember(batch.issues, {{p.id, q.id}, lo, hi, issue}, request.issue_limit);
    }
}

/// @brief Visit possible neighbors without allocating candidate pairs.
/// @param nodes Shared hierarchy.
/// @param index Root of the current subtree.
/// @param entries Permuted arc references.
/// @param item Query arc starting in this tile.
/// @param visit Process one candidate in canonical path order.
template <class Visit>
void descend(std::span<const Node> nodes, std::size_t index, std::span<const Entry> entries,
             const Entry& item, const Visit& visit) {
    const auto& node = nodes[index];
    if (!candidate(item.bounds, node.bounds)) return;
    if (node.right) {
        descend(nodes, index + 1, entries, item, visit);
        descend(nodes, node.right, entries, item, visit);
        return;
    }
    const auto id = item.track->source;
    for (const auto& other : entries.subspan(node.first, node.count)) {
        const auto peer = other.track->source;
        if (peer == id || (peer < id && other.bounds.first == item.bounds.first)) continue;
        if (!candidate(item.bounds, other.bounds)) continue;
        if (id < peer)
            visit(item, other);
        else
            visit(other, item);
    }
}
} // namespace

/// @brief Immutable index contents shared by concurrent queries.
struct Search::Data {
    Request request;                ///< Screening controls.
    std::span<const Source> roster; ///< Borrowed source metadata.
    std::int64_t tile;              ///< Tile whose arcs own the reported overlaps.
    std::vector<Entry> entries;     ///< Arc references permuted into contiguous subtrees.
    std::vector<Node> nodes;        ///< Flat preorder hierarchy.
};

std::expected<Search, Error> Search::make(const Request& request, std::span<const Source> roster,
                                          std::span<const Slice> tracks, std::int64_t tile) {
    if (request.tile_ns <= 0) return std::unexpected(Error::invalid_tile_width);
    const auto positive = [](double x) { return std::isfinite(x) && x > 0.; };
    const auto& pair = request.pair;
    if ((!request.volumes && !positive(pair.sphere.radius_m)) ||
        !positive(pair.minimum_speed_mps) || !pc::valid_policy(pair.covariance_policy) ||
        !pair.methods.empty() ||
        (pair.method && pair_screen::registered(*pair.method) == methods::Method::unknown))
        return std::unexpected(Error::invalid_request);
    for (const auto& radius : {pair.primary, pair.secondary})
        if (radius && !positive(radius->meters)) return std::unexpected(Error::invalid_request);
    bool has_box = false;
    for (const auto& source : roster) {
        if (source.radius_m && !positive(*source.radius_m))
            return std::unexpected(Error::invalid_source);
        if (request.volumes && source.box_m) {
            if (!source.enclosing_radius()) return std::unexpected(Error::invalid_volume);
            has_box = true;
        }
    }
    if (request.volumes && !has_box) return std::unexpected(Error::invalid_volume);
    if (!covers_contact(request, roster))
        return std::unexpected(request.volumes ? Error::invalid_volume : Error::invalid_request);

    auto data = std::make_unique<Data>(Data{request, roster, tile, {}, {}});
    auto& entries = data->entries;
    std::optional<ReferenceFrame> frame;
    for (const auto& track : tracks) {
        if (track.source >= roster.size()) return std::unexpected(Error::invalid_source);
        if (track.arcs.empty() || track.edges.size() != track.arcs.size() + 1)
            return std::unexpected(Error::invalid_slice);
        const auto& source = roster[track.source];
        const auto radius = request.volumes ? source.enclosing_radius() : pair.sphere.radius_m;
        if (!radius) return std::unexpected(Error::invalid_volume);
        for (std::size_t i = 0; i < track.arcs.size(); ++i) {
            const auto lo = track.edges[i], hi = track.edges[i + 1];
            if (lo >= hi) return std::unexpected(Error::invalid_slice);
            const auto& arc = track.arcs[i];
            if (arc.status != trajectory::Status::available) continue;
            if (lo < arc.state.begin || hi > arc.state.end ||
                (arc.frame != ReferenceFrame::gcrf && arc.frame != ReferenceFrame::eme2000) ||
                (frame && *frame != arc.frame))
                return std::unexpected(Error::invalid_slice);
            frame = arc.frame;
            if (tile_of(lo, request.tile_ns) > tile ||
                tile_of({hi.tai_ns - 1}, request.tile_ns) < tile)
                continue;
            const auto bounds = envelope(track, i, *radius);
            if (!bounds) return std::unexpected(Error::invalid_slice);
            entries.push_back({*bounds, &track, i});
        }
    }
    if (entries.size() < 2) {
        entries.clear();
    } else {
        data->nodes.reserve(entries.size() / 2 + 1);
        build(entries, data->nodes, 0, entries.size());
    }
    return Search{std::move(data)};
}

Search::Search(std::unique_ptr<const Data> data) noexcept : data_(std::move(data)) {
}
Search::~Search() = default;
Search::Search(Search&&) noexcept = default;
Search& Search::operator=(Search&&) noexcept = default;

std::size_t Search::size() const noexcept {
    return data_ ? data_->entries.size() : 0;
}

void Search::query(std::size_t index, Batch& batch) const {
    if (index >= size()) {
        if (!batch.error) batch.error = Error::invalid_index;
        ++batch.unresolved;
        return;
    }
    const auto& d = *data_;
    const auto& item = d.entries[index];
    if (tile_of(item.bounds.first, d.request.tile_ns) != d.tile) return;
    descend(d.nodes, 0, d.entries, item,
            [&](const Entry& a, const Entry& b) { refine(d.request, d.roster, a, b, batch); });
}

Batch merge(std::vector<Batch> parts, std::size_t issue_limit) {
    if (parts.empty()) return {};
    auto result = std::move(parts.front());
    for (auto& peer : std::span{parts}.subspan(1)) {
        if (!result.error) result.error = peer.error;
        result.refined += peer.refined;
        result.unresolved += peer.unresolved;
        for (auto& issue : peer.issues)
            remember(result.issues, std::move(issue), issue_limit);
        result.events.insert(result.events.end(), std::make_move_iterator(peer.events.begin()),
                             std::make_move_iterator(peer.events.end()));
    }
    std::ranges::sort(result.events, {},
                      [](const Event& e) { return std::tie(e.tca, e.ids, e.files); });
    return result;
}

Batch search(const Request& request, std::span<const Source> roster, std::span<const Slice> tracks,
             std::int64_t tile) {
    const auto index = Search::make(request, roster, tracks, tile);
    if (!index) return {{}, 0, 1, {}, index.error()};
    std::vector<Batch> parts(1);
    for (std::size_t i = 0; i < index->size(); ++i)
        index->query(i, parts.front());
    return merge(std::move(parts), request.issue_limit);
}
} // namespace conjkit::fleet_minima
