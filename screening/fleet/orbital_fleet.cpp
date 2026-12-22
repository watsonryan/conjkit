/**
 * @file orbital_fleet.cpp
 * @brief Prepare deterministic whole-pair geometric studies from normalized source products.
 * @author Watson
 */
#include "orbital_inventory.hpp"
#include <conjkit/errors.hpp>
#include "screening/refinement/relative_cubic.hpp"

#include <algorithm>
#include <cfenv>
#include <limits>

namespace conjkit::orbital_fleet {
namespace {
/// @brief Serialize the exact axes and shape discriminator for one endpoint.
/// @param[in,out] out Canonical input stream.
/// @param volume Sphere, box or ellipsoid in meters.
void shape(detail::Writer& out, const screen::Volume& volume) {
    out.word(volume.index());
    if (const auto* s = std::get_if<screen::Sphere>(&volume))
        out.number(s->radius_m);
    else if (const auto* b = std::get_if<screen::Box>(&volume))
        out.vector(b->half_widths_m);
    else
        out.vector(std::get<screen::Ellipsoid>(volume).semi_axes_m);
}

/// @brief Bind both the source model and the actual numerical controls used for exclusion.
/// @param plan Normalized inputs, roles, profiles, numerical method and budget.
/// @return Stable identity of the requested geometric problem.
digest::Hash identity(const Plan& plan) {
    detail::Writer out("conjkit.orbital-fleet.v1:relative-cubic,closed-slab,hull-v1");
    out.append(plan.ledger.identity());
    out.append(plan.volume_profile);
    out.word(plan.protected_id.value_or(0));
    out.number(plan.options.tolerance_s);
    out.word(plan.options.max_depth);
    out.word(plan.options.max_nodes);
    out.word(plan.volumes.size());
    for (const auto& sweep : plan.volumes) {
        out.word(bool(sweep));
        if (!sweep) continue;
        shape(out, sweep->first);
        shape(out, sweep->last);
        out.vector(sweep->begin_frame);
        out.vector(sweep->end_frame);
        out.number(sweep->dimension_error_m);
        out.number(sweep->rotation_error_rad);
    }
    out.word(plan.ledger.tracks().size());
    for (const auto& track : plan.ledger.tracks()) {
        out.append(track.provenance);
        for (const auto& arc : track.arcs) {
            out.word(arc.status);
            out.word(arc.segment);
            out.word(arc.frame);
            out.word(arc.profile);
            out.word(arc.degree);
            out.word(arc.impulse_at_start);
            for (const auto& control : arc.control_m)
                out.vector(control);
            out.number(arc.control_roundoff_m);
            out.word(bool(arc.error));
            if (arc.error) {
                out.number(arc.error->position_m);
                out.word(bool(arc.error->derivative_m));
                if (arc.error->derivative_m) out.number(*arc.error->derivative_m);
            }
        }
    }
    return out.state.finish();
}

/// @brief Convert an available bounded curve only. Unbounded trajectories remain explicit gaps.
/// @param arc Restricted one-sided trajectory.
/// @return Closed Bernstein model including positional and derivative error.
std::optional<index::Cubic> bounded(const trajectory::Arc& arc) {
    if (arc.status != trajectory::Status::available || !arc.error) return {};
    return index::Cubic{arc.control_m, *arc.error, arc.impulse_at_start};
}

/// @brief Classify any-time contact independently of the number of visits or TCA candidates.
/// @param study Whole pair refinement, including both endpoint limits.
/// @param s Index of the closed time slab.
/// @return Geometric disposition of the entire interval.
fleet::Status disposition(const schedule::Study& study, std::size_t s) {
    const auto& slab = study.slabs[s];
    using enum schedule::Status;
    switch (slab.status) {
    case missing_motion:
    case missing_both:
    case missing_volume:
        return fleet::Status::gap;
    case invalid_volume:
    case invalid_motion:
    case arithmetic_range:
        return fleet::Status::fault;
    case analyzed:
        break;
    }
    using enum screen::Occupancy;
    if (study.boundaries[s].after == inside || study.boundaries[s + 1].before == inside)
        return fleet::Status::hit;
    auto status = fleet::Status::outside;
    for (const auto& cell : std::span{study.cells}.subspan(slab.first_cell, slab.count)) {
        if (cell.occupancy == inside) return fleet::Status::hit;
        if (cell.occupancy == unresolved) status = fleet::Status::unresolved;
    }
    return status;
}

/// @brief Count all unordered pairs without overflowing a representable product.
/// @param n Number of objects, at least one.
/// @return Triangular count, provided that the final value fits.
std::size_t triangular(std::size_t n) {
    return n % 2 ? n * ((n - 1) / 2) : (n / 2) * (n - 1);
}
} // namespace

namespace detail {
std::expected<Inventory, Failure> inventory(const Plan& plan) {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    if (std::fegetround() != FE_TONEAREST || !(tiny + tiny > tiny))
        return std::unexpected(schedule::Error::unsupported_environment);
    const auto edges = plan.ledger.edges();
    const auto tracks = plan.ledger.tracks();
    if (edges.size() < 2 || plan.volumes.size() != edges.size() - 1)
        return std::unexpected(fleet::Error::invalid_grid);
    if (plan.volume_profile == digest::Hash{}) return std::unexpected(fleet::Error::invalid_volume);
    const auto& options = plan.options;
    if (!(options.tolerance_s > 0.) || !std::isfinite(options.tolerance_s) ||
        options.max_depth > screen::max_refinement_depth || !options.max_nodes)
        return std::unexpected(schedule::Error::invalid_options);
    const auto n = tracks.size();
    if (n < 2) return std::unexpected(fleet::Error::invalid_catalog);
    std::optional<std::size_t> focus;
    if (plan.protected_id) {
        const auto it = std::ranges::find(tracks, *plan.protected_id, &trajectory::Track::id);
        if (it == tracks.end()) return std::unexpected(fleet::Error::invalid_catalog);
        focus = static_cast<std::size_t>(it - tracks.begin());
    }
    const auto capacity = std::numeric_limits<std::size_t>::max() / plan.volumes.size();
    const auto a = focus ? 1 : n % 2 ? n : n / 2;
    const auto b = focus || !(n % 2) ? n - 1 : (n - 1) / 2;
    if (capacity / a < b) return std::unexpected(fleet::Error::inventory_overflow);
    return Inventory{a * b, focus, identity(plan)};
}

std::pair<std::size_t, std::size_t> locate(const Inventory& catalog, std::size_t n,
                                           std::size_t ordinal) {
    if (catalog.focus) return {*catalog.focus, ordinal + (ordinal >= *catalog.focus)};
    // Row i starts after all pairs except the triangle of the remaining n-i objects.
    auto offset = [&](std::size_t i) { return catalog.pairs - triangular(n - i); };
    std::size_t low = 0, high = n - 1;
    while (high - low > 1) {
        const auto middle = low + (high - low) / 2;
        if (offset(middle) <= ordinal)
            low = middle;
        else
            high = middle;
    }
    return {low, low + 1 + (ordinal - offset(low))};
}

std::expected<Study, Failure> range(const Plan& plan, const Inventory& catalog, std::size_t first,
                                    std::size_t end, Mode mode) {
    if (first >= end || end > catalog.pairs) return std::unexpected(fleet::Error::invalid_catalog);
    if (mode != Mode::indexed && mode != Mode::exhaustive)
        return std::unexpected(schedule::Error::invalid_options);
    Study result{catalog.snapshot,
                 plan.ledger.identity(),
                 plan.volume_profile,
                 plan.ledger.request().frame,
                 {},
                 {}};
    result.pairs.reserve(end - first);
    auto& counts = result.coverage;
    const auto tracks = plan.ledger.tracks();
    const auto slabs = plan.volumes.size();
    std::vector<schedule::Slab> models(slabs);
    for (std::size_t ordinal = first; ordinal < end; ++ordinal) {
        const auto [i, j] = locate(catalog, tracks.size(), ordinal);
        const auto& a = tracks[i];
        const auto& b = tracks[j];
        for (std::size_t s = 0; s < slabs; ++s) {
            const auto& x = a.arcs[s];
            const auto& y = b.arcs[s];
            models[s] = index::detail::relative(bounded(x), bounded(y), plan.volumes[s]);
            // Preserve the discontinuity marker even if one side has no physical bound.
            models[s].impulse_at_start = x.impulse_at_start || y.impulse_at_start;
        }
        auto detail = (mode == Mode::indexed ? schedule::scan_indexed : schedule::scan)(
            plan.ledger.edges(), models, plan.options);
        if (!detail) return error_of(detail);
        Pair pair{a.id, b.id, a.provenance, b.provenance, {}, std::move(*detail)};
        pair.records.reserve(slabs);
        for (std::size_t s = 0; s < slabs; ++s) {
            const auto& x = a.arcs[s];
            const auto& y = b.arcs[s];
            const auto status = disposition(pair.detail, s);
            pair.records.push_back(
                {x.segment, y.segment, x.status, y.status, bool(x.error), bool(y.error), status});
            ++counts.total;
            counts.pruned += pair.detail.slabs[s].exclusion.has_value();
            counts.outside += status == fleet::Status::outside;
            counts.hits += status == fleet::Status::hit;
            counts.unresolved += status == fleet::Status::unresolved;
            counts.missing += status == fleet::Status::gap;
            counts.faults += status == fleet::Status::fault;
        }
        result.pairs.push_back(std::move(pair));
    }
    counts.tested = counts.total - counts.pruned;
    return result;
}
} // namespace detail

bool Study::classified() const noexcept {
    if (!coverage.total || coverage.unresolved || coverage.faults || coverage.missing ||
        coverage.hits + coverage.outside != coverage.total)
        return false;
    auto remaining = coverage.total;
    for (const auto& pair : pairs) {
        if (pair.detail.unavailable || pair.records.empty() || pair.records.size() > remaining ||
            pair.records.size() != pair.detail.slabs.size() ||
            !std::ranges::all_of(pair.detail.visits, &schedule::Visit::confirmed))
            return false;
        remaining -= pair.records.size();
    }
    return remaining == 0;
}

std::expected<Study, Failure> scan(const Plan& plan, Mode mode) {
    const auto catalog = detail::inventory(plan);
    if (!catalog) return error_of(catalog);
    return detail::range(plan, *catalog, 0, catalog->pairs, mode);
}
} // namespace conjkit::orbital_fleet
