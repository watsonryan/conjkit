/**
 * @file tiles.cpp
 * @brief Prepare reusable original support and process sparse, independent time tiles.
 * @author Watson
 */
#include <conjkit/tiles.hpp>
#include <conjkit/errors.hpp>
#include "orbital_inventory.hpp"
#include "screening/refinement/relative_cubic.hpp"
#include "io/src/trajectory_index.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>

namespace conjkit::tiles {
namespace {
using orbital_fleet::detail::Writer;
using relative_roundoff::infinity;
using relative_roundoff::plus;
using trajectory::detail::Indexed;
using Status = fleet::Status;                 ///< Disposition of one closed interval.
using Shape = std::optional<schedule::Sweep>; ///< A complete sweep or an explicit profile gap.

/// @return Whether strict directed rounding bounds can be constructed on this thread.
bool strict() {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    return std::fegetround() == FE_TONEAREST && tiny + tiny > tiny;
}

/// @brief The failure of a thread whose arithmetic cannot support the scheduler's bounds.
/// It is the scheduler's own error, so a caller does not read it as a fault of the plan.
constexpr Failure unsupported{schedule::Error::unsupported_environment};

/// @brief Read a shape's Cartesian dimensions.
/// @param shape Sphere, box or ellipsoid.
/// @return Equivalent radius, half-widths or semi-axes.
Vec3 axes(const screen::Volume& shape) {
    if (auto s = std::get_if<screen::Sphere>(&shape))
        return {s->radius_m, s->radius_m, s->radius_m};
    if (auto b = std::get_if<screen::Box>(&shape)) return b->half_widths_m;
    return std::get<screen::Ellipsoid>(shape).semi_axes_m;
}

/// @brief Confirm shape admissibility through the same schedule validator used by refinement.
/// @param edges Two requested endpoints.
/// @param volume Original sweep, possibly missing.
/// @return Conservative support in every direction or infinity to force explicit assessment.
double radius(std::span<const Instant> edges, const Shape& volume) {
    if (!volume) return infinity;
    const schedule::Slab input{schedule::Motion{{}, {0., 0.}}, volume};
    auto check = schedule::scan(edges, {&input, 1}, {1., 0, 1});
    if (!check || check->unavailable) return infinity;
    double limit = 0.;
    for (const auto* shape : {&volume->first, &volume->last}) {
        double r = 0.;
        for (double v : axes(*shape)) {
            const auto x = plus(v, volume->dimension_error_m);
            // The 1-norm encloses the circumsphere of a box in any orientation.
            r = std::holds_alternative<screen::Box>(*shape) ? plus(r, x) : std::max(r, x);
        }
        limit = std::max(limit, r);
    }
    return limit;
}

/// @brief Bind a packet to every emitted value, independent of memory layout.
/// @param packet Input identity, certificates and explicit records.
/// @return Domain-separated digest excluding the digest field itself.
digest::Hash seal(const Packet& packet) {
    Writer out("conjkit.tiles.packet.v1");
    out.append(packet.snapshot);
    out.word(packet.ordinal);
    const auto& p = packet.proof;
    out.word(p.first);
    out.word(p.end);
    out.number(p.radius_m);
    out.word(p.hulls.size());
    for (const auto& h : p.hulls) {
        out.word(h.id);
        out.vector(h.low);
        out.vector(h.high);
        out.word(h.bounded);
        out.word(h.covariance_supported);
    }
    out.word(packet.records.size());
    for (const auto& r : packet.records) {
        out.word(r.primary);
        out.word(r.secondary);
        out.word(r.slab);
        out.word(r.status);
        out.word(r.covariance_supported);
    }
    out.word(packet.visits.size());
    for (const auto& v : packet.visits) {
        out.word(v.primary);
        out.word(v.secondary);
        out.word(v.confirmed);
        for (const auto& x : {v.begin, v.end}) {
            out.word(x.low.tai_ns);
            out.word(x.high.tai_ns);
            out.number(x.fraction);
        }
    }
    out.word(packet.limits.size());
    for (const auto& e : packet.limits) {
        out.word(e.primary);
        out.word(e.secondary);
        const auto& b = e.edge;
        out.word(b.time.tai_ns);
        out.word(b.impulse);
        for (auto x : {b.before, b.after}) {
            out.word(bool(x));
            if (x) out.word(*x);
        }
        out.word(bool(b.owner));
        if (b.owner) out.word(*b.owner);
    }
    return out.state.finish();
}

/// @brief Enclose all original support intervals intersecting the active tile.
/// @param source Independently indexed state and covariance times.
/// @param request Original error and spacing contract.
/// @param lo First instant of this tile.
/// @param hi Final instant of this tile.
/// @return Complete outward hull or an explicit instruction to refine every incident pair.
Hull enclose(const Indexed& source, const trajectory::Request& request, Instant lo, Instant hi) {
    Hull h{source.id, {}, {}, true, true};
    h.low.fill(infinity);
    h.high.fill(-infinity);
    auto it = std::upper_bound(source.knots.begin(), source.knots.end(), lo);
    while (lo < hi) {
        const Instant next = std::min(hi, *it++);
        const auto arc = source.arc(request, lo, next);
        lo = next;
        h.covariance_supported &= arc.covariance_status == trajectory::Status::available;
        h.bounded &= arc.status == trajectory::Status::available && arc.error.has_value();
        if (!h.bounded) continue;
        for (unsigned j = 0; j < 3; ++j) {
            double a = infinity, b = -infinity;
            for (const auto& control : arc.control_m) {
                a = std::min(a, control[j]);
                b = std::max(b, control[j]);
            }
            h.low[j] = std::min(h.low[j], std::nextafter(a - arc.error->position_m, -infinity));
            h.high[j] = std::max(h.high[j], std::nextafter(b + arc.error->position_m, infinity));
            if (!std::isfinite(h.low[j]) || !std::isfinite(h.high[j])) h.bounded = false;
        }
    }
    if (!h.bounded) {
        h.low = {};
        h.high = {};
    }
    return h;
}

/// @brief Convert one source arc to a bounded absolute cubic.
/// @param a Original one-sided trajectory.
/// @return Controls, uniform error and discontinuity marker or a gap.
std::optional<index::Cubic> curve(const trajectory::Arc& a) {
    if (a.status != trajectory::Status::available || !a.error) return {};
    return index::Cubic{a.control_m, *a.error, a.impulse_at_start};
}

/// @brief Classify the entire refined interval using both endpoints and all interior cells.
/// @param result Continuous schedule.
/// @param i Index of a local interval.
/// @return Contact, exclusion, uncertainty or missing support.
Status classify(const schedule::Study& result, std::size_t i) {
    const auto& p = result.slabs[i];
    using enum schedule::Status;
    if (p.status == missing_both || p.status == missing_motion || p.status == missing_volume)
        return Status::gap;
    if (p.status != analyzed) return Status::fault;
    using enum screen::Occupancy;
    if (result.boundaries[i].after == inside || result.boundaries[i + 1].before == inside)
        return Status::hit;
    auto status = Status::outside;
    for (const auto& c : std::span(result.cells).subspan(p.first_cell, p.count)) {
        if (c.occupancy == inside) return Status::hit;
        if (c.occupancy == unresolved) status = Status::unresolved;
    }
    return status;
}

/// @brief Combine asynchronous subintervals without losing unavailable work.
/// @param a Disposition accumulated so far.
/// @param b Current subinterval.
/// @return Worst unsupported disposition or any-time geometric decision.
Status combine(Status a, Status b) {
    for (auto s : {Status::fault, Status::gap, Status::hit, Status::unresolved})
        if (a == s || b == s) return s;
    return Status::outside;
}
} // namespace

/// @brief Immutable source indices and owned time profile, shared across independent jobs.
struct Inventory::Data {
    trajectory::Request request{};                         ///< Normalization contract.
    std::vector<io::Offset> offsets{};                     ///< Pinned UTC schedule.
    std::chrono::year_month_day until{};                   ///< First unsupported UTC day.
    std::vector<std::shared_ptr<const Indexed>> sources{}; ///< One index per unique source.
    std::vector<Instant> edges{};                          ///< Reporting grid only.
    std::vector<Shape> volumes{};                          ///< Original sweeps by bin.
    std::vector<double> support{};                         ///< Conservative support by bin.
    std::vector<std::size_t> changing{}; ///< Bins requiring an exact source alignment.
    std::size_t width{};                 ///< Maximum number of reporting bins per time tile.
    std::size_t capacity{};              ///< Maximum number of surviving pairs per time tile.
    std::size_t pairs{};                 ///< Job width, maximum candidate pairs and population.
    std::optional<std::size_t> focus{};  ///< Protected object's input index.
    screen::RefinementOptions options{}; ///< Per-interval refinement controls.
    digest::Hash policy{};               ///< Bound numerical policy.
    digest::Hash snapshot{};             ///< Policy and full immutable snapshot.

    /// @brief Check changing profile alignment and share existing knots on sparse replacement.
    /// @param source Original provider trajectory.
    /// @return Immutable source index or a policy violation.
    std::expected<std::shared_ptr<const Indexed>, Failure> bind(const auto& source) const {
        if (!source.id || !source.revision || source.product.object_id.empty())
            return std::unexpected(Error::invalid_plan);
        auto value = trajectory::detail::bind(source, {offsets, until}, request);
        if (!value) return std::unexpected(Failure{value.error()});
        for (auto i : changing) {
            auto knot = std::upper_bound(value->knots.begin(), value->knots.end(), edges[i]);
            if (*knot < edges[i + 1]) return std::unexpected(Error::invalid_plan);
        }
        return std::make_shared<Indexed>(std::move(*value));
    }

    /// @brief Bind the actual ordered source identities to the frozen scheduling policy.
    void freeze() {
        Writer out("conjkit.tiles.catalog.v1");
        out.append(policy);
        out.word(sources.size());
        for (const auto& source : sources)
            out.append(source->provenance);
        snapshot = out.state.finish();
    }

    /// @brief Derive and solve the local union of exactly two supported time grids.
    /// @param a Primary source index.
    /// @param b Secondary source index.
    /// @param[in,out] packet Destination for all reporting bins on this candidate.
    /// @return Nothing, or the exhausted budget or the rejected schedule.
    std::expected<void, Failure> refine(std::size_t a, std::size_t b, Packet& packet) const {
        const auto& p = packet.proof;
        const auto base = packet.records.size();
        if (base / (p.end - p.first) >= capacity) return std::unexpected(Error::budget);
        if (!focus && a > b) std::swap(a, b);
        const auto& x = *sources[a];
        const auto& y = *sources[b];
        const auto id = x.id, other = y.id;
        auto i = std::upper_bound(x.knots.begin(), x.knots.end(), edges[p.first]);
        auto j = std::upper_bound(y.knots.begin(), y.knots.end(), edges[p.first]);
        std::vector<Instant> times{edges[p.first]};
        std::vector<schedule::Slab> models;
        std::vector<std::size_t> bins;
        for (auto s = p.first; s < p.end; ++s) {
            auto& record = packet.records.emplace_back(id, other, s, Status::outside, true);
            while (times.back() < edges[s + 1]) {
                if (models.size() >= request.max_intervals) return std::unexpected(Error::budget);
                const auto lo = times.back(), hi = std::min({*i, *j, edges[s + 1]});
                const auto left = x.arc(request, lo, hi), right = y.arc(request, lo, hi);
                record.covariance_supported &=
                    left.covariance_status == trajectory::Status::available &&
                    right.covariance_status == trajectory::Status::available;
                auto model = index::detail::relative(curve(left), curve(right), volumes[s]);
                model.impulse_at_start = left.impulse_at_start || right.impulse_at_start;
                models.push_back(model);
                bins.push_back(s);
                times.push_back(hi);
                if (*i == hi) ++i;
                if (*j == hi) ++j;
            }
        }
        const auto result = schedule::scan_indexed(times, models, options);
        if (!result) return std::unexpected(Failure{result.error()});
        for (std::size_t s = 0; s < models.size(); ++s) {
            auto& record = packet.records[base + (bins[s] - p.first)];
            record.status = combine(record.status, classify(*result, s));
        }
        for (auto boundary : result->boundaries) {
            if (boundary.owner)
                boundary.owner = bins[*boundary.owner];
            else if (boundary.time != times.front() && boundary.time != times.back())
                continue;
            packet.limits.push_back({id, other, boundary});
        }
        auto point = [&](const schedule::Cell& c, double u) {
            return Point{times[c.slab], times[c.slab + 1], u};
        };
        for (const auto& v : result->visits) {
            const auto& start = result->cells[v.first_cell];
            const auto& stop = result->cells[v.end_cell - 1];
            packet.visits.push_back({id, other, point(start, start.begin_fraction),
                                     point(stop, stop.end_fraction), v.confirmed});
        }
        return {};
    }
};

std::expected<Inventory, Failure> prepare(const Plan& plan) {
    const auto& r = plan.request;
    const auto& o = plan.options;
    if (plan.native.size() > std::numeric_limits<std::size_t>::max() - plan.sources.size())
        return std::unexpected(Error::budget);
    const auto n = plan.sources.size() + plan.native.size();
    if (!strict()) return std::unexpected(unsupported);
    if (!plan.tile_slabs || !plan.max_pair_tiles || plan.volumes.empty() ||
        plan.edges.size() != plan.volumes.size() + 1 || plan.edges.front() != r.begin ||
        plan.edges.back() != r.end || !r.max_intervals || r.max_spacing.count() <= 0 ||
        (r.frame != io::Frame::eme2000 && r.frame != io::Frame::gcrf) ||
        (r.default_profile != trajectory::Profile::linear &&
         r.default_profile != trajectory::Profile::cubic) ||
        !r.splits.empty() || r.expected_identity || n < 2 || plan.profile == digest::Hash{} ||
        !(o.tolerance_s > 0.) || !std::isfinite(o.tolerance_s) || !o.max_nodes ||
        o.max_depth > screen::max_refinement_depth)
        return std::unexpected(Error::invalid_plan);
    const auto a = plan.protected_id ? 1 : n % 2 ? n : n / 2;
    const auto b = plan.protected_id || !(n % 2) ? n - 1 : (n - 1) / 2;
    if (std::numeric_limits<std::size_t>::max() / a / b < plan.volumes.size())
        return std::unexpected(Error::budget);
    auto data = std::make_shared<Inventory::Data>();
    data->request = r;
    data->offsets.assign(plan.offsets.changes.begin(), plan.offsets.changes.end());
    data->until = plan.offsets.end;
    data->edges.assign(plan.edges.begin(), plan.edges.end());
    data->volumes.assign(plan.volumes.begin(), plan.volumes.end());
    data->pairs = a * b;
    data->width = plan.tile_slabs;
    data->capacity = plan.max_pair_tiles;
    data->options = o;
    Writer out("conjkit.tiles.policy.v1");
    out.append(plan.profile);
    out.word(plan.tile_slabs);
    out.word(plan.protected_id.value_or(0));
    out.word(plan.max_pair_tiles);
    out.word(r.max_intervals);
    out.number(o.tolerance_s);
    out.word(o.max_depth);
    out.word(o.max_nodes);
    out.word(plan.volumes.size());
    out.word(r.begin.tai_ns);
    for (std::size_t i = 0; i < plan.volumes.size(); ++i) {
        if (plan.edges[i] >= plan.edges[i + 1]) return std::unexpected(Error::invalid_plan);
        const auto& v = plan.volumes[i];
        data->support.push_back(radius(plan.edges.subspan(i, 2), v));
        out.word(plan.edges[i + 1].tai_ns);
        out.word(bool(v));
        if (!v) continue;
        out.word(v->first.index());
        out.vector(axes(v->first));
        out.word(v->last.index());
        out.vector(axes(v->last));
        out.vector(v->begin_frame);
        out.vector(v->end_frame);
        out.number(v->rotation_error_rad);
        out.number(v->dimension_error_m);
        if (v->first.index() != v->last.index() || axes(v->first) != axes(v->last) ||
            v->begin_frame != v->end_frame)
            data->changing.push_back(i);
    }
    data->policy = out.state.finish();
    std::set<std::uint64_t> ids;
    std::set<std::string_view> names;
    const auto append = [&](const auto& source) -> std::expected<void, Failure> {
        if (!ids.insert(source.id).second || !names.insert(source.product.object_id).second)
            return std::unexpected(Error::invalid_plan);
        if (source.id == plan.protected_id) data->focus = data->sources.size();
        auto bound = data->bind(source);
        if (!bound) return error_of(bound);
        data->sources.push_back(std::move(*bound));
        return {};
    };
    for (const auto& source : plan.sources)
        if (const auto added = append(source); !added) return error_of(added);
    for (const auto& source : plan.native)
        if (const auto added = append(source); !added) return error_of(added);
    if (plan.protected_id && !data->focus) return std::unexpected(Error::invalid_plan);
    data->freeze();
    Inventory inventory;
    inventory.data_ = std::move(data);
    return inventory;
}

std::expected<Inventory, Failure>
Inventory::overlay(std::span<const trajectory::Source> replacements,
                   std::span<const trajectory::NativeSource> native) const {
    if (!strict()) return std::unexpected(unsupported);
    if (replacements.empty() && native.empty()) return std::unexpected(Error::invalid_plan);
    auto data = std::make_shared<Data>(*data_);
    std::set<std::uint64_t> ids;
    const auto replace = [&](const auto& source) -> std::expected<void, Failure> {
        auto it = std::ranges::find(data->sources, source.id, &Indexed::id);
        if (it == data->sources.end() || !ids.insert(source.id).second ||
            (*it)->object_id != source.product.object_id || (*it)->revision >= source.revision)
            return std::unexpected(Error::invalid_plan);
        auto bound = data->bind(source);
        if (!bound) return error_of(bound);
        *it = std::move(*bound);
        return {};
    };
    for (const auto& source : replacements)
        if (const auto replaced = replace(source); !replaced) return error_of(replaced);
    for (const auto& source : native)
        if (const auto replaced = replace(source); !replaced) return error_of(replaced);
    data->freeze();
    Inventory result;
    result.data_ = std::move(data);
    return result;
}

std::size_t Inventory::size() const noexcept {
    return 1 + (data_->volumes.size() - 1) / data_->width;
}
digest::Hash Inventory::identity() const noexcept {
    return data_->snapshot;
}

std::expected<Packet, Failure> Inventory::run(std::size_t ordinal) const {
    if (!strict()) return std::unexpected(unsupported);
    if (ordinal >= size()) return std::unexpected(Error::invalid_tile);
    const auto& d = *data_;
    Packet packet{ordinal, identity()};
    auto& p = packet.proof;
    p.first = ordinal * d.width;
    p.end = p.first + std::min(d.width, d.volumes.size() - p.first);
    p.radius_m = *std::max_element(d.support.begin() + p.first, d.support.begin() + p.end);
    std::vector<std::size_t> order, unbounded;
    p.hulls.reserve(d.sources.size());
    Vec3 widths{};
    for (std::size_t k = 0; k < d.sources.size(); ++k) {
        const auto& h = p.hulls.emplace_back(
            enclose(*d.sources[k], d.request, d.edges[p.first], d.edges[p.end]));
        if (!h.bounded || !std::isfinite(p.radius_m))
            unbounded.push_back(k);
        else {
            order.push_back(k);
            for (unsigned j = 0; j < 3; ++j)
                widths[j] += h.high[j] - h.low[j];
        }
    }
    const auto high = [&](std::size_t index, std::size_t j) {
        return std::nextafter(p.hulls[index].high[j] + p.radius_m, infinity);
    };
    const auto consider = [&](std::size_t a, std::size_t b) -> std::expected<void, Failure> {
        if (p.hulls[a].bounded && p.hulls[b].bounded)
            for (unsigned j = 0; j < 3; ++j)
                if (high(a, j) < p.hulls[b].low[j] || high(b, j) < p.hulls[a].low[j]) return {};
        return d.refine(a, b, packet);
    };
    if (d.focus) {
        for (std::size_t b = 0; b < d.sources.size(); ++b)
            if (*d.focus != b)
                if (const auto refined = consider(*d.focus, b); !refined) return error_of(refined);
    } else {
        // Sort once and visit only pairs whose expanded intervals still overlap on this axis.
        const auto axis = std::min_element(widths.begin(), widths.end()) - widths.begin();
        std::ranges::sort(order, [&](std::size_t a, std::size_t b) {
            return std::pair(p.hulls[a].low[axis], a) < std::pair(p.hulls[b].low[axis], b);
        });
        for (std::size_t i = 0; i < order.size(); ++i) {
            const auto limit = high(order[i], axis);
            for (auto j = i + 1; j < order.size() && p.hulls[order[j]].low[axis] <= limit; ++j)
                if (const auto refined = consider(order[i], order[j]); !refined)
                    return error_of(refined);
        }
        for (std::size_t i = 0; i < unbounded.size(); ++i) {
            for (auto j : order)
                if (const auto refined = d.refine(unbounded[i], j, packet); !refined)
                    return error_of(refined);
            for (auto j = i + 1; j < unbounded.size(); ++j)
                if (const auto refined = d.refine(unbounded[i], unbounded[j], packet); !refined)
                    return error_of(refined);
        }
    }
    p.content = seal(packet);
    return packet;
}

namespace {
/// @brief Restore chronological order, both one-sided boundary limits and unique ownership.
/// @param[in,out] result Verified data in tile order, including unresolved local boundaries.
/// @param edges Frozen reporting edges.
void reconcile(Study& result, std::span<const Instant> edges) {
    const auto key = [](const auto& x) { return std::pair{x.primary, x.secondary}; };
    std::ranges::sort(result.records, {}, [&](const auto& x) { return std::pair{key(x), x.slab}; });
    auto& events = result.events;
    auto event_key = [&](const auto& x) { return std::pair{key(x), x.edge.time}; };
    std::ranges::stable_sort(events, {}, event_key);
    std::size_t used = 0;
    for (std::size_t i = 0; i < events.size(); ++i) {
        auto event = events[i];
        auto& b = event.edge;
        if (i + 1 < events.size() && event_key(event) == event_key(events[i + 1])) {
            const auto& right = events[++i].edge;
            b.after = right.after;
            b.impulse |= right.impulse;
            if (!b.owner) b.owner = right.owner;
        } else {
            // An absent neighboring packet record can only be a certified broad-phase miss.
            if (!b.before && b.time != edges.front() && std::ranges::binary_search(edges, b.time)) {
                const auto s = static_cast<std::size_t>(
                    std::lower_bound(edges.begin(), edges.end(), b.time) - edges.begin());
                if (!std::ranges::binary_search(
                        result.records, std::pair{key(event), s - 1}, {},
                        [&](const auto& x) { return std::pair{key(x), x.slab}; }))
                    b.before = screen::Occupancy::outside;
            }
            if (!b.after && b.time != edges.back() && std::ranges::binary_search(edges, b.time)) {
                const auto s = static_cast<std::size_t>(
                    std::lower_bound(edges.begin(), edges.end(), b.time) - edges.begin());
                if (!std::ranges::binary_search(
                        result.records, std::pair{key(event), s}, {},
                        [&](const auto& x) { return std::pair{key(x), x.slab}; }))
                    b.after = screen::Occupancy::outside;
            }
        }
        if (b.owner) events[used++] = event;
    }
    events.resize(used);
    auto& visits = result.visits;
    std::ranges::stable_sort(visits, {}, key);
    used = 0;
    for (const auto& v : visits) {
        if (used && key(visits[used - 1]) == key(v) && visits[used - 1].end.fraction == 1. &&
            v.begin.fraction == 0. && visits[used - 1].end.high == v.begin.low) {
            const auto target = std::pair{key(v), v.begin.low};
            const auto it = std::ranges::lower_bound(events, target, {}, event_key);
            auto retained = [](auto side) { return side && *side != screen::Occupancy::outside; };
            if (it != events.end() && event_key(*it) == target && retained(it->edge.before) &&
                retained(it->edge.after)) {
                visits[used - 1].end = v.end;
                visits[used - 1].confirmed |= v.confirmed;
                continue;
            }
        }
        visits[used++] = v;
    }
    visits.resize(used);
}

/// @brief Stream one tile at a time, optionally checking untrusted packets against exact replay.
/// @param roster Validated frozen inventory.
/// @param edges Reporting boundaries.
/// @param pairs Required pair population.
/// @param submitted Submitted canonical result digests, or empty for serial execution.
/// @param stop Optional cancellation probe checked between jobs.
/// @return Only fully reconciled results.
std::expected<Study, Failure> collect(const Inventory& roster, std::span<const Instant> edges,
                                      std::size_t pairs,
                                      std::span<const std::optional<digest::Hash>> submitted,
                                      const std::function<bool()>& stop) {
    Study result{};
    Writer out("conjkit.tiles.result.v1");
    out.append(roster.identity());
    auto& c = result.coverage;
    c.total = pairs * (edges.size() - 1);
    for (std::size_t i = 0; i < roster.size(); ++i) {
        if (stop && stop()) return std::unexpected(Error::interrupted);
        auto packet = roster.run(i);
        if (!packet) return error_of(packet);
        if (!submitted.empty() && submitted[i] != packet->proof.content)
            return std::unexpected(Error::conflict);
        out.append(packet->proof.content);
        result.proofs.push_back(std::move(packet->proof));
        result.records.insert(result.records.end(), packet->records.begin(), packet->records.end());
        result.visits.insert(result.visits.end(), packet->visits.begin(), packet->visits.end());
        result.events.insert(result.events.end(), packet->limits.begin(), packet->limits.end());
    }
    if (stop && stop()) return std::unexpected(Error::interrupted);
    for (const auto& r : result.records) {
        c.faults += r.status == Status::fault;
        c.missing += r.status == Status::gap;
        c.hits += r.status == Status::hit;
        c.unresolved += r.status == Status::unresolved;
    }
    c.tested = result.records.size();
    c.pruned = c.total - c.tested;
    c.outside = c.total - c.faults - c.missing - c.hits - c.unresolved;
    reconcile(result, edges);
    result.identity = out.state.finish();
    return result;
}
} // namespace

std::expected<Study, Failure> Inventory::scan(const std::function<bool()>& stop) const {
    return collect(*this, data_->edges, data_->pairs, {}, stop);
}

std::expected<Study, Failure> Inventory::join(std::span<const Packet> packets,
                                              const std::function<bool()>& stop) const {
    std::vector<std::optional<digest::Hash>> submitted(size());
    for (const auto& p : packets) {
        if (p.snapshot != identity()) return std::unexpected(Error::stale);
        if (p.ordinal >= size()) return std::unexpected(Error::invalid_tile);
        auto& slot = submitted[p.ordinal];
        if ((slot && slot != p.proof.content) || p.proof.content != seal(p))
            return std::unexpected(Error::conflict);
        slot = p.proof.content;
    }
    if (std::ranges::any_of(submitted, [](const auto& v) { return !v; }))
        return std::unexpected(Error::missing);
    return collect(*this, data_->edges, data_->pairs, submitted, stop);
}
} // namespace conjkit::tiles
