/**
 * @file pair_geometry.cpp
 * @brief Survey nominal separation on the original interpolation stencils.
 * @author Watson
 */
#include <conjkit/pair_geometry.hpp>
#include "closest.hpp"

namespace conjkit::pair_screen {
std::optional<Relative> relative(const trajectory::Arc& primary, const trajectory::Arc& secondary,
                                 Instant t) noexcept {
    const auto a = detail::sample(primary, t, 0.), b = detail::sample(secondary, t, 0.);
    Relative point;
    for (unsigned j = 0; j < 3; ++j) {
        point.position_m[j] = (b.position[j] - a.position[j]).hi;
        point.velocity_mps[j] = (b.velocity[j] - a.velocity[j]).hi;
    }
    const auto norm = [](const Vec3& v) { return std::hypot(v[0], v[1], v[2]); };
    if (!std::isfinite(norm(point.position_m)) || !std::isfinite(norm(point.velocity_mps)))
        return {};
    point.rtn_m = detail::rtn(a, point.position_m);
    return point;
}

Survey survey(const trajectory::Ledger& ledger) {
    Survey result;
    // The compensated squared range decides between nearly equal candidates.
    std::optional<detail::Closest> best;
    const auto grid = ledger.edges();
    const auto tracks = ledger.tracks();
    for (std::size_t i = 0; i + 1 < grid.size(); ++i) {
        std::string_view why;
        for (const auto& track : tracks) {
            why = trajectory::status_reason(track.arcs[i].status);
            if (!why.empty()) break;
        }
        if (why.empty() && tracks.size() == 2) {
            const auto point =
                detail::closest(tracks[0].arcs[i], tracks[1].arcs[i], grid[i], grid[i + 1]);
            if (!point)
                why = point.error();
            else if (!best || (point->squared - best->squared).hi < 0.)
                best = *point;
        }
        if (why.empty())
            ++result.available;
        else if (!result.gaps.empty() && result.gaps.back().end == grid[i] &&
                 result.gaps.back().reason == why)
            result.gaps.back().end = grid[i + 1];
        else
            result.gaps.push_back({grid[i], grid[i + 1], why});
    }
    if (best)
        result.minimum = Minimum{best->tca,      best->miss_m,   best->speed_mps,
                                 best->position, best->velocity, best->rtn_m};
    return result;
}
} // namespace conjkit::pair_screen
