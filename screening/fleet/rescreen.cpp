/**
 * @file rescreen.cpp
 * @brief Validate full trajectory replacements and compare closed pair-slabs with nominal geometry.
 * @author Watson
 */
#include <conjkit/rescreen.hpp>
#include "split_bounds.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "Split interval enclosures require strict floating point"
#endif

namespace conjkit::rescreen {
namespace {
/**
 * @brief Validate replacements against the nominal primary and resolve forward parent references.
 * @param primary Protected track in the validated nominal catalog.
 * @param variants All candidates and dispersions in caller order.
 * @return First study failure or no error.
 */
std::optional<Error> validate(const fleet::Track& primary, std::span<const Variant> variants) {
    std::map<std::uint64_t, bool> is_candidate;
    for (const auto& variant : variants) {
        if (!variant.id) return Error::invalid_id;
        if (!is_candidate.emplace(variant.id, !variant.candidate_id).second)
            return Error::duplicate_id;
        if (variant.replacement.id != primary.id) return Error::wrong_object;
        if (variant.replacement.states.size() != primary.states.size()) return Error::wrong_size;
    }
    for (const auto& variant : variants) {
        if (!variant.candidate_id) continue;
        const auto parent = is_candidate.find(*variant.candidate_id);
        if (parent == is_candidate.end() || !parent->second) return Error::bad_parent;
    }
    return {};
}

/**
 * @brief Identify a unique row within a single-primary inventory.
 * @param row Fleet record for the fixed primary.
 * @return Slab index and secondary object ID in comparison order.
 */
auto key(const fleet::Record& row) {
    return std::pair{row.slab, row.secondary};
}

/**
 * @brief Preserve deterministic report ordering independently of index traversal.
 * @param plan One trajectory scenario on the common fleet grid.
 * @return Non-outside records ordered for comparison and coverage counts or a structural failure.
 */
std::expected<index::Result, fleet::Error> ordered_scan(const fleet::Plan& plan) {
    auto result = index::scan(plan);
    if (result && !std::ranges::is_sorted(result->candidates, {}, key))
        std::ranges::sort(result->candidates, {}, key);
    return result;
}

/// @brief Bound one pair on a reporting interval using the states of its enclosing source slab.
/// @param plan Original snapshot with a fixed volume.
/// @param primary Supplied nominal or alternative track.
/// @param other Unchanged secondary.
/// @param source Source slab index.
/// @param slab Output slab index.
/// @param interval Closed output interval in seconds.
/// @return Geometric status, gap or numerical fault.
fleet::Record split_pair(const fleet::Plan& plan, const fleet::Track& primary,
                         const fleet::Track& other, std::size_t source, std::size_t slab,
                         screen::Window interval) {
    fleet::Record row{primary.id, other.id, slab, fleet::Status::gap, {}, {}};
    const auto& a = primary.states[source];
    const auto& b = other.states[source];
    if (!a || !b) return row;
    const auto finite = [](const Vec3& v) {
        return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
    };
    if (!finite(a->position_m) || !finite(a->velocity_mps) || !finite(b->position_m) ||
        !finite(b->velocity_mps)) {
        row.status = fleet::Status::fault;
        row.fault = screen::Error::invalid_motion;
        return row;
    }
    const auto arc =
        detail::rebase(*a, *b, {plan.edges_s[source], plan.edges_s[source + 1]}, interval);
    const auto pass = arc ? detail::classify(*arc, plan.volume) : std::unexpected(arc.error());
    if (!pass) {
        row.status = fleet::Status::fault;
        row.fault = pass.error();
        return row;
    }
    row.pass = *pass;
    row.status = pass->contact == screen::Contact::outside      ? fleet::Status::outside
                 : pass->contact == screen::Contact::intersects ? fleet::Status::hit
                                                                : fleet::Status::unresolved;
    return row;
}

/// @brief Screen the full catalog on a sorted superset of the source edges.
/// @param plan Validated catalog in object ID order.
/// @param primary Original or replacement primary, on the source grid.
/// @param edges Sorted reporting edges in seconds.
/// @return Counts and non-outside records ordered by slab and secondary ID.
index::Result split_inventory(const fleet::Plan& plan, const fleet::Track& primary,
                              std::span<const double> edges) {
    index::Result result{};
    auto& c = result.coverage;
    std::size_t source = 0;
    for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
        if (edges[i] == plan.edges_s[source + 1]) ++source;
        for (const auto& other : plan.tracks) {
            if (other.id == primary.id) continue;
            auto row = split_pair(plan, primary, other, source, i, {edges[i], edges[i + 1]});
            ++c.tested;
            switch (row.status) {
            case fleet::Status::outside:
                ++c.outside;
                continue;
            case fleet::Status::hit:
                ++c.hits;
                break;
            case fleet::Status::unresolved:
                ++c.unresolved;
                break;
            case fleet::Status::gap:
                ++c.missing;
                break;
            case fleet::Status::fault:
                ++c.faults;
                break;
            }
            result.candidates.push_back(row);
        }
    }
    c.total = c.tested;
    return result;
}

/**
 * @brief Distinguish an established new contact from incomplete historical evidence.
 * @param nominal Original disposition at this pair-slab.
 * @param current Disposition with the replacement trajectory.
 * @return Contact comparison for one retained replacement row.
 */
Change classify(fleet::Status nominal, fleet::Status current) {
    if (current != fleet::Status::hit) return Change::unconfirmed;
    if (nominal == fleet::Status::outside) return Change::introduced_hit;
    if (nominal == fleet::Status::hit) return Change::repeated_hit;
    return Change::unknown_history;
}

/**
 * @brief Join two sorted inventories of retained records on the common comparison key.
 * @param variant Source of the replacement ID and optional candidate ID.
 * @param current Complete index result for the replacement.
 * @param nominal All retained rows of the original scan.
 * @return Variant summary with every retained row annotated by nominal status.
 */
Scenario compare(const Variant& variant, const index::Result& current,
                 std::span<const fleet::Record> nominal) {
    Scenario result{variant.id, variant.candidate_id, current.coverage, {}};
    result.retained.reserve(current.candidates.size());
    auto previous = nominal.begin();
    for (const auto& row : current.candidates) {
        while (previous != nominal.end() && key(*previous) < key(row))
            ++previous;
        // A successful index scan omits only proven outside rows.
        const auto status = previous != nominal.end() && key(*previous) == key(row)
                                ? previous->status
                                : fleet::Status::outside;
        const auto change = classify(status, row.status);
        if (change == Change::introduced_hit) ++result.new_hits;
        result.retained.push_back({row, status, change});
    }
    return result;
}
/// @brief Use identical track validation and nominal comparisons for both reporting grids.
/// @param plan Original single-primary snapshot in SI units.
/// @param variants Complete replacements on the original grid.
/// @param cuts Additional times for a split scan, absent for an indexed scan.
/// @return Full comparison on the requested grid or the first structural error.
std::expected<Result, Failure> compare_paths(const fleet::Plan& plan,
                                             std::span<const Variant> variants,
                                             std::optional<std::span<const double>> cuts) {
    if (!plan.protected_id) return std::unexpected(Error::protected_required);
    if (variants.empty()) return std::unexpected(Error::empty_variants);

    // Sort a private track view once. The underlying state spans remain read-only.
    std::vector<fleet::Track> tracks(plan.tracks.begin(), plan.tracks.end());
    std::ranges::sort(tracks, {}, &fleet::Track::id);
    auto query = plan;
    query.tracks = tracks;
    const auto id = *plan.protected_id;
    auto primary = std::ranges::find(tracks, id, &fleet::Track::id);
    Result result{id, {}, {plan.edges_s.begin(), plan.edges_s.end()}, plan.volume, {}, {}};
    auto& edges = result.edges_s;
    if (cuts) {
        // Validate the original grid and catalog before subdividing any source intervals.
        fleet::Record probe{};
        auto page = fleet::scan(query, 0, {&probe, 1});
        if (!page) return std::unexpected(page.error());
        for (auto t : *cuts) {
            if (!(t >= plan.edges_s.front() && t <= plan.edges_s.back()))
                return std::unexpected(fleet::Error::invalid_grid);
            edges.push_back(t);
        }
        std::ranges::sort(edges);
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        if (edges.size() - 1 > std::numeric_limits<std::size_t>::max() / (tracks.size() - 1))
            return std::unexpected(fleet::Error::inventory_overflow);
    }
    const auto inventory = [&]() -> std::expected<index::Result, fleet::Error> {
        if (cuts) return split_inventory(query, *primary, edges);
        return ordered_scan(query);
    };
    auto nominal = inventory();
    if (!nominal) return std::unexpected(nominal.error());
    result.nominal = std::move(*nominal);
    if (auto error = validate(*primary, variants)) return std::unexpected(*error);
    result.secondary_ids.reserve(tracks.size() - 1);
    for (const auto& track : tracks)
        if (track.id != id) result.secondary_ids.push_back(track.id);

    result.variants.reserve(variants.size());
    for (const auto& variant : variants) {
        *primary = variant.replacement;
        auto current = inventory();
        if (!current) return std::unexpected(current.error());
        result.variants.push_back(compare(variant, *current, result.nominal.candidates));
    }
    return result;
}
} // namespace

std::expected<Result, Failure> scan(const fleet::Plan& plan, std::span<const Variant> variants) {
    return compare_paths(plan, variants, {});
}

std::expected<Result, Failure> scan_split(const fleet::Plan& plan,
                                          std::span<const Variant> variants,
                                          std::span<const double> times_s) {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    if (std::fegetround() != FE_TONEAREST || !(tiny + tiny > tiny))
        return std::unexpected(Error::unsupported_environment);
    return compare_paths(plan, variants, times_s);
}
} // namespace conjkit::rescreen
