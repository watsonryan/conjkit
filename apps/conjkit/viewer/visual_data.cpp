/**
 * @file visual_data.cpp
 * @brief Sample the nominal trajectory for display without changing any screening decisions.
 * @author Watson
 */
#include "screening/report.hpp"
#include "json.hpp"
#include "pair_geometry.hpp"
#include <algorithm>
#include <set>

namespace conjkit::case_io::pair {
std::string trace(const Inputs& inputs, const pair_screen::Result& result) {
    using namespace pair_screen::detail;
    const auto grid = inputs.ledger.edges();
    const auto tracks = inputs.ledger.tracks();
    std::set<Instant> times;
    // Retain the resolved event markers even for a visit shorter than the plotting cadence.
    for (const auto& v : result.visits) {
        times.insert(v.begin);
        times.insert(v.end);
        if (v.tca_offset_ns) times.insert(display_time(v));
    }
    const auto span = elapsed(grid.front(), grid.back());
    constexpr unsigned intervals = 240;
    for (unsigned i = 0; i <= intervals; ++i) {
        const auto offset = (span / intervals) * i + (span % intervals) * i / intervals;
        times.insert(
            Instant{static_cast<std::int64_t>(std::uint64_t(grid.front().tai_ns) + offset)});
    }
    json::List rows;
    const auto present = [&](std::size_t i) {
        return tracks[0].arcs[i].status == trajectory::Status::available &&
               tracks[1].arcs[i].status == trajectory::Status::available;
    };
    std::size_t i{};
    bool split{};
    for (const auto t : times) {
        while (i + 2 < grid.size() && t >= grid[i + 1]) {
            ++i;
            split |= !present(i) || tracks[0].arcs[i].impulse_at_start ||
                     tracks[1].arcs[i].impulse_at_start;
        }
        if (!present(i)) {
            split = true;
            continue;
        }
        const auto a = sample(tracks[0].arcs[i], t, 0.), b = sample(tracks[1].arcs[i], t, 0.);
        Vec3 position{}, velocity{};
        for (unsigned j = 0; j < 3; ++j) {
            position[j] = (b.position[j] - a.position[j]).hi;
            velocity[j] = (b.velocity[j] - a.velocity[j]).hi;
        }
        const auto norm = [](Vec3 v) { return std::hypot(v[0], v[1], v[2]); };
        if (!std::isfinite(norm(position)) || !std::isfinite(norm(velocity))) {
            split = true;
            continue;
        }
        const auto axes = rtn(a, position);
        if (split && !rows.empty()) rows.emplace_back("null");
        split = false;
        json::List values{json::number(delta_ns(grid.front(), t) * 1e-9)};
        for (auto coordinate : position)
            values.push_back(json::number(coordinate));
        values.push_back(json::number(norm(velocity)));
        for (unsigned j = 0; j < 3; ++j)
            values.push_back(axes && std::isfinite((*axes)[j]) ? json::number((*axes)[j]) : "null");
        rows.push_back(json::list(values));
    }
    return json::list(rows);
}
} // namespace conjkit::case_io::pair
