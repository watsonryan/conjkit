/**
 * @file index.cpp
 * @brief Conservative swept intervals with exact fleet fallback.
 * @author Watson
 */
#include <conjkit/index.hpp>
#include <conjkit/errors.hpp>

#include "screening/refinement/relative_cubic.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "conjkit indexing requires strict IEEE floating point"
#endif

namespace conjkit::index {
namespace {
/// @brief Swept Cartesian bounds padded for closed contact and rounding.
struct Bounds {
    std::size_t track; ///< Original track offset.
    Vec3 low;          ///< Inclusive lower bounds in meters.
    Vec3 high;         ///< Inclusive upper bounds in meters.
};

/**
 * @brief Expand the fixed shape to axis-aligned support lengths.
 * @param volume Validated fleet shape.
 * @return Half widths in meters.
 */
Vec3 widths(const screen::Volume& volume) {
    if (auto sphere = std::get_if<screen::Sphere>(&volume))
        return {sphere->radius_m, sphere->radius_m, sphere->radius_m};
    if (auto box = std::get_if<screen::Box>(&volume)) return box->half_widths_m;
    return std::get<screen::Ellipsoid>(volume).semi_axes_m;
}

/**
 * @brief Restrict pruning to the arithmetic envelope derived in docs/index.md.
 * @param axes Shape support in meters.
 * @return True if the environment and dimensions permit pruning.
 */
bool supported(const Vec3& axes) {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    if (std::fegetround() != FE_TONEAREST || !(tiny + tiny > tiny)) return false;
    for (double a : axes)
        if (a < 0x1p-20 || a > 0x1p40) return false;
    return true;
}

/**
 * @brief Bound one trajectory or mark it for unconditional fleet testing.
 * @param track Original catalog offset.
 * @param state Starting state in meters and meters per second, or a gap.
 * @param h Binary64 slab duration in seconds.
 * @param axes Shape support in meters.
 * @return Padded closed bounds or no value when pruning is unsafe.
 */
std::optional<Bounds> enclose(std::size_t track, const std::optional<CartesianState>& state,
                              double h, const Vec3& axes) {
    if (!state) return {};
    Bounds b{track, {}, {}};
    for (std::size_t k = 0; k < 3; ++k) {
        double x = state->position_m[k], v = state->velocity_mps[k];
        if (!(std::abs(x) <= 0x1p40 && std::abs(v) <= 0x1p20) || (v != 0 && std::abs(v) < 0x1p-40))
            return {};
        double end = std::fma(v, h, x);
        // Each object carries a full half-width and an extra rounding allowance.
        double pad = axes[k] + 0x1p-40 * (1 + std::abs(x) + std::abs(v) * h);
        b.low[k] = std::min(x, end) - pad;
        b.high[k] = std::max(x, end) + pad;
    }
    return b;
}

/**
 * @brief Test closed overlap on every axis.
 * @param a First swept bounds in meters.
 * @param b Second swept bounds in meters.
 * @return True unless some coordinate strictly separates the two intervals.
 */
bool overlap(const Bounds& a, const Bounds& b) {
    for (std::size_t k = 0; k < 3; ++k)
        if (a.high[k] < b.low[k] || b.high[k] < a.low[k]) return false;
    return true;
}

/**
 * @brief Select the largest span relative to mean swept width.
 * @param boxes At least two indexable tracks with bounds in meters.
 * @return Axis index, preferring earlier axes on ties.
 */
std::size_t sweep_axis(std::span<const Bounds> boxes) {
    std::size_t best = 0;
    double score = 0;
    for (std::size_t k = 0; k < 3; ++k) {
        double lo = boxes.front().low[k], hi = boxes.front().high[k], sum = 0;
        for (const auto& b : boxes) {
            lo = std::min(lo, b.low[k]);
            hi = std::max(hi, b.high[k]);
            sum += b.high[k] - b.low[k];
        }
        if (!std::isfinite(sum) || !(sum > 0.) || !std::isfinite(hi - lo)) continue;
        double ratio = (hi - lo) / sum;
        if (ratio > score) {
            best = k;
            score = ratio;
        }
    }
    return best;
}

/// @brief Visit all possible overlaps, including every pair with an unindexable member.
/// @tparam Visit Callable accepting two original catalog offsets.
/// @param boxes Usable coordinate bounds, sorted in place.
/// @param fallback Track offsets with missing or unsafe bounds.
/// @param visit Pair classifier.
template <class Visit>
void sweep(std::vector<Bounds>& boxes, std::span<const std::size_t> fallback, Visit visit) {
    for (std::size_t i = 0; i < fallback.size(); ++i) {
        for (const auto& b : boxes)
            visit(fallback[i], b.track);
        for (std::size_t j = 0; j < i; ++j)
            visit(fallback[i], fallback[j]);
    }
    if (boxes.size() < 2) return;
    const auto k = sweep_axis(boxes);
    std::sort(boxes.begin(), boxes.end(), [k](const Bounds& a, const Bounds& b) {
        return a.low[k] == b.low[k] ? a.track < b.track : a.low[k] < b.low[k];
    });
    for (std::size_t i = 0; i < boxes.size(); ++i)
        for (std::size_t j = i + 1; j < boxes.size() && boxes[j].low[k] <= boxes[i].high[k]; ++j)
            if (overlap(boxes[i], boxes[j])) visit(boxes[i].track, boxes[j].track);
}

/// @brief Classify selected rows with the same two-track kernel as the exhaustive inventory.
struct Query {
    const fleet::Plan& plan;             ///< Borrowed original catalog and grid.
    Result result;                       ///< Accumulated rows and counts.
    std::optional<fleet::Error> fault{}; ///< First failed pair. Later pairs are skipped.

    /**
     * @brief Evaluate one pair in original plan orientation, unless an earlier pair failed.
     * @param i Primary offset.
     * @param j Secondary offset.
     * @param slab Original slab offset.
     */
    void test(std::size_t i, std::size_t j, std::size_t slab) {
        if (fault) return;
        if (!plan.protected_id && j < i) std::swap(i, j);
        std::array tracks{plan.tracks[i], plan.tracks[j]};
        for (auto& t : tracks)
            t.states = t.states.subspan(slab, 1);
        fleet::Record row{};
        auto page =
            fleet::scan({plan.edges_s.subspan(slab, 2), tracks, plan.volume, {}}, 0, {&row, 1});
        if (!page) {
            fault = page.error();
            return;
        }
        row.slab = slab;
        auto& c = result.coverage;
        ++c.tested;
        c.hits += page->hits;
        c.faults += page->faults;
        c.missing += page->missing;
        c.unresolved += page->unresolved;
        if (row.status != fleet::Status::outside) result.candidates.push_back(row);
    }

    /**
     * @brief Compare the selected primary directly against all other bounds.
     * @param slab Original slab offset.
     * @param focus Protected track offset.
     * @param axes Shape support in meters.
     * @param h Duration in seconds, zero to disable pruning.
     */
    void primary(std::size_t slab, std::size_t focus, const Vec3& axes, double h) {
        auto a = h != 0. ? enclose(focus, plan.tracks[focus].states[slab], h, axes) : std::nullopt;
        for (std::size_t j = 0; j < plan.tracks.size(); ++j) {
            if (j == focus) continue;
            auto b = a ? enclose(j, plan.tracks[j].states[slab], h, axes) : std::nullopt;
            if (!b || overlap(*a, *b)) test(focus, j, slab);
        }
    }
};
} // namespace

// Validate once, then partition each slab into swept and fallback tracks.
std::expected<Result, fleet::Error> scan(const fleet::Plan& plan) {
    // Sort only the validation view to avoid the unordered-ID quadratic duplicate check.
    std::vector<fleet::Track> ordered;
    auto validation = plan;
    if (!std::ranges::is_sorted(plan.tracks, {}, &fleet::Track::id)) {
        ordered.assign(plan.tracks.begin(), plan.tracks.end());
        std::ranges::sort(ordered, {}, &fleet::Track::id);
        validation.tracks = ordered;
    }
    fleet::Record probe{};
    auto page = fleet::scan(validation, 0, {&probe, 1});
    if (!page) return error_of(page);
    Query q{plan, {}};
    auto& counts = q.result.coverage;
    counts.total = page->total;
    auto axes = widths(plan.volume);
    bool safe = supported(axes);
    std::size_t focus = 0;
    if (plan.protected_id)
        focus = std::ranges::find(plan.tracks, *plan.protected_id, &fleet::Track::id) -
                plan.tracks.begin();
    std::vector<Bounds> boxes;
    if (!plan.protected_id) boxes.reserve(plan.tracks.size());
    std::vector<std::size_t> fallback;
    for (std::size_t slab = 0; slab + 1 < plan.edges_s.size(); ++slab) {
        double h = plan.edges_s[slab + 1] - plan.edges_s[slab];
        if (!safe || h > 0x1p20) h = 0;
        if (plan.protected_id) {
            q.primary(slab, focus, axes, h);
            if (q.fault) return std::unexpected(*q.fault);
            continue;
        }
        boxes.clear();
        fallback.clear();
        for (std::size_t i = 0; i < plan.tracks.size(); ++i) {
            auto b = h != 0. ? enclose(i, plan.tracks[i].states[slab], h, axes) : std::nullopt;
            if (b)
                boxes.push_back(*b);
            else
                fallback.push_back(i);
        }
        sweep(boxes, fallback, [&](std::size_t i, std::size_t j) { q.test(i, j, slab); });
        if (q.fault) return std::unexpected(*q.fault);
    }
    counts.pruned = counts.total - counts.tested;
    counts.outside = counts.total - q.result.candidates.size();
    return std::move(q.result);
}

namespace {
/// @brief Enclose the complete Bernstein hull with position error and half-shape padding.
/// @param track Original catalog offset.
/// @param arc Individual object's cubic or gap.
/// @param axes Fixed volume half widths or semi-axes.
/// @return Outward coordinate intervals or unconditional refinement.
std::optional<Bounds> hull(std::size_t track, const std::optional<Cubic>& arc, const Vec3& axes) {
    using namespace relative_roundoff;
    if (!arc || !detail::usable(*arc)) return {};
    Bounds result{track, {}, {}};
    for (unsigned k = 0; k < 3; ++k) {
        double lo = arc->control_m.front()[k], hi = lo;
        for (const auto& p : arc->control_m) {
            lo = std::min(lo, p[k]);
            hi = std::max(hi, p[k]);
        }
        const double pad = plus(arc->error.position_m, times(.5, axes[k]));
        result.low[k] = std::nextafter(lo - pad, -infinity);
        result.high[k] = std::nextafter(hi + pad, infinity);
        if (!std::isfinite(result.low[k]) || !std::isfinite(result.high[k])) return {};
    }
    return result;
}

/// @brief Map single-slab schedule evidence to a closed-time fleet disposition.
/// @param study Refinement with one partition and two independent edges.
/// @return Only an analyzed slab without possible visits can be outside.
fleet::Status disposition(const schedule::Study& study) {
    if (study.unavailable)
        return study.slabs.front().status == schedule::Status::missing_motion
                   ? fleet::Status::gap
                   : fleet::Status::fault;
    if (study.visits.empty()) return fleet::Status::outside;
    return std::ranges::any_of(study.visits, &schedule::Visit::confirmed)
               ? fleet::Status::hit
               : fleet::Status::unresolved;
}

/// @brief Validate all structural and floating-point requirements before any exclusion.
/// @param plan Immutable absolute path catalog.
/// @param options Per-pair schedule controls.
/// @return Total requested pair-slab count or an invalid plan.
std::expected<std::size_t, BoundedFailure> inventory(const BoundedPlan& plan,
                                                     screen::RefinementOptions options) {
    volatile const double tiny = std::numeric_limits<double>::denorm_min();
    if (std::fegetround() != FE_TONEAREST || !(tiny + tiny > tiny))
        return std::unexpected(schedule::Error::unsupported_environment);
    if (!(options.tolerance_s > 0.) || !std::isfinite(options.tolerance_s) || !options.max_nodes ||
        options.max_depth > screen::max_refinement_depth)
        return std::unexpected(schedule::Error::invalid_options);
    if (plan.edges.size() < 2) return std::unexpected(fleet::Error::invalid_grid);
    const auto slabs = plan.edges.size() - 1;
    for (std::size_t i = 0; i < slabs; ++i)
        if (plan.edges[i + 1] <= plan.edges[i]) return std::unexpected(fleet::Error::invalid_grid);
    for (const auto axis : widths(plan.volume))
        if (!(axis > 0.) || !std::isfinite(axis))
            return std::unexpected(fleet::Error::invalid_volume);
    const auto n = plan.tracks.size();
    if (n < 2) return std::unexpected(fleet::Error::invalid_catalog);
    const auto p = plan.protected_id ? 1 : n % 2 ? n : n / 2;
    const auto q = plan.protected_id || !(n % 2) ? n - 1 : (n - 1) / 2;
    if (slabs > std::numeric_limits<std::size_t>::max() / p / q)
        return std::unexpected(fleet::Error::inventory_overflow);
    std::vector<std::uint64_t> ids;
    ids.reserve(n);
    for (const auto& track : plan.tracks) {
        if (!track.id || track.arcs.size() != slabs)
            return std::unexpected(fleet::Error::invalid_catalog);
        ids.push_back(track.id);
    }
    std::ranges::sort(ids);
    if (std::ranges::adjacent_find(ids) != ids.end() ||
        (plan.protected_id && !std::ranges::binary_search(ids, *plan.protected_id)))
        return std::unexpected(fleet::Error::invalid_catalog);
    return p * q * slabs;
}
} // namespace

std::expected<BoundedResult, BoundedFailure> bounded(const BoundedPlan& plan,
                                                     screen::RefinementOptions options) {
    const auto n = inventory(plan, options);
    if (!n) return error_of(n);
    BoundedResult result{};
    auto& counts = result.coverage;
    counts.total = *n;
    const auto axes = widths(plan.volume);
    const auto focus =
        plan.protected_id
            ? static_cast<std::size_t>(
                  std::ranges::find(plan.tracks, *plan.protected_id, &BoundedTrack::id) -
                  plan.tracks.begin())
            : 0;
    std::vector<Bounds> boxes;
    std::vector<std::size_t> fallback;
    // The first failed pair ends the scan. Later pairs of the same sweep are skipped.
    std::optional<schedule::Error> fault;
    for (std::size_t slab = 0; slab + 1 < plan.edges.size(); ++slab) {
        auto refine = [&](std::size_t i, std::size_t j) {
            if (fault) return;
            if (!plan.protected_id && i > j) std::swap(i, j);
            const auto& a = plan.tracks[i];
            const auto& b = plan.tracks[j];
            const auto input = detail::relative(a.arcs[slab], b.arcs[slab],
                                                schedule::Sweep{plan.volume, plan.volume});
            auto detail = schedule::scan(plan.edges.subspan(slab, 2), {&input, 1}, options);
            if (!detail) {
                fault = detail.error();
                return;
            }
            const auto status = disposition(*detail);
            ++counts.tested;
            if (status == fleet::Status::outside) return;
            counts.hits += status == fleet::Status::hit;
            counts.faults += status == fleet::Status::fault;
            counts.missing += status == fleet::Status::gap;
            counts.unresolved += status == fleet::Status::unresolved;
            result.candidates.push_back({a.id, b.id, slab, status, std::move(*detail)});
        };
        const auto primary =
            plan.protected_id ? hull(focus, plan.tracks[focus].arcs[slab], axes) : std::nullopt;
        boxes.clear();
        fallback.clear();
        for (std::size_t i = 0; i < plan.tracks.size(); ++i) {
            if (plan.protected_id && i == focus) continue;
            const auto box = hull(i, plan.tracks[i].arcs[slab], axes);
            if (plan.protected_id) {
                if (!box || !primary || overlap(*primary, *box)) refine(focus, i);
            } else if (box) {
                boxes.push_back(*box);
            } else {
                fallback.push_back(i);
            }
        }
        if (!plan.protected_id) sweep(boxes, fallback, refine);
        if (fault) return std::unexpected(*fault);
    }
    counts.pruned = counts.total - counts.tested;
    counts.outside = counts.total - result.candidates.size();
    return result;
}
} // namespace conjkit::index
