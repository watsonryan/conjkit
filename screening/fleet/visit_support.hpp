/**
 * @file visit_support.hpp
 * @brief Prove connected geometric contact separately from minimum and probability evidence.
 * @author Watson
 */
#pragma once
#include <conjkit/schedule.hpp>
#include <utility>

namespace conjkit::schedule::detail {
/// @brief Grid edge followed by a dyadic time fraction within its slab.
using Point = std::pair<std::size_t, double>;

/// @brief Closed interval on which every time is certified inside the volume.
struct Interior {
    Point begin; ///< First definite time on this side.
    Point end;   ///< Last definite time on this side.
};

/// @brief Decide when monotone range implies monotone membership.
/// @param volumes Common nominal and replacement screening profile.
/// @return True only for a sphere of known fixed radius throughout the profile.
inline bool fixed_sphere(std::span<const std::optional<Sweep>> volumes) noexcept {
    std::optional<double> radius;
    for (const auto& volume : volumes) {
        if (!volume || volume->dimension_error_m != 0.) return false;
        for (const auto* shape : {&volume->first, &volume->last}) {
            const auto* ball = std::get_if<screen::Sphere>(shape);
            if (!ball || (radius && *radius != ball->radius_m)) return false;
            radius = ball->radius_m;
        }
    }
    return radius.has_value();
}

/// @brief Certify a single connected visit, retaining only guaranteed contact times.
/// @details Uncertain cells may extend the visit on either side of a definite core. Each
/// such band must be localized and strictly monotone toward or away from a fixed sphere.
/// A reversal, a stationary band or an interior uncertainty can hide another visit.
/// @param study Ordered complete cell and edge inventories.
/// @param first First retained cell of one physical side.
/// @param end Exclusive last cell of this piece.
/// @param sphere True if monotonicity of range suffices for the membership test.
/// @return Guaranteed interior, possibly a single endpoint, or absent on insufficient proof.
inline std::optional<Interior> interior(const Study& study, std::size_t first, std::size_t end,
                                        bool sphere) noexcept {
    using enum screen::Occupancy;
    const auto& a = study.cells[first];
    const auto& b = study.cells[end - 1];
    const bool start = a.begin_fraction == 0. && study.boundaries[a.slab].after == inside;
    const bool stop = b.end_fraction == 1. && study.boundaries[b.slab + 1].before == inside;
    std::optional<Interior> core;
    if (start) core = Interior{{a.slab, 0.}, {a.slab, 0.}};
    bool leaving = false;
    for (auto i = first; i < end; ++i) {
        const auto& c = study.cells[i];
        if (c.occupancy == inside) {
            if (leaving) return {};
            if (!core) core = Interior{{c.slab, c.begin_fraction}, {}};
            core->end = {c.slab, c.end_fraction};
            continue;
        }
        if (!sphere || c.occupancy != unresolved || c.stop != Stop::tolerance) return {};
        leaving = core.has_value();
        const auto required =
            leaving ? screen::RangeTrend::increasing : screen::RangeTrend::decreasing;
        if (c.trend != required) return {};
    }
    if (!core && stop) return Interior{{b.slab, 1.}, {b.slab, 1.}};
    return core;
}
} // namespace conjkit::schedule::detail
