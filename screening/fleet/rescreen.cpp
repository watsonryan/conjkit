/**
 * @file rescreen.cpp
 * @brief Validate full trajectory replacements and compare closed pair-slabs with nominal geometry.
 * @author Watson
 */
#include <conjkit/rescreen.hpp>

#include <algorithm>
#include <map>
#include <utility>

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
} // namespace

std::expected<Result, Failure> scan(const fleet::Plan& plan, std::span<const Variant> variants) {
    if (!plan.protected_id) return std::unexpected(Error::protected_required);
    if (variants.empty()) return std::unexpected(Error::empty_variants);

    // Sort a private track view once. The underlying state spans remain read-only.
    std::vector<fleet::Track> tracks(plan.tracks.begin(), plan.tracks.end());
    std::ranges::sort(tracks, {}, &fleet::Track::id);
    auto query = plan;
    query.tracks = tracks;
    auto nominal = ordered_scan(query);
    if (!nominal) return std::unexpected(nominal.error());

    const auto id = *plan.protected_id;
    auto primary = std::ranges::find(tracks, id, &fleet::Track::id);
    if (auto error = validate(*primary, variants)) return std::unexpected(*error);
    Result result{
        id, {}, {plan.edges_s.begin(), plan.edges_s.end()}, plan.volume, std::move(*nominal), {}};
    result.secondary_ids.reserve(tracks.size() - 1);
    for (const auto& track : tracks)
        if (track.id != id) result.secondary_ids.push_back(track.id);

    result.variants.reserve(variants.size());
    for (const auto& variant : variants) {
        *primary = variant.replacement;
        auto current = ordered_scan(query);
        if (!current) return std::unexpected(current.error());
        result.variants.push_back(compare(variant, *current, result.nominal.candidates));
    }
    return result;
}
} // namespace conjkit::rescreen
