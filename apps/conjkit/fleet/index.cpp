/**
 * @file index.cpp
 * @brief Screen overlapping trajectory intervals using a spatial hierarchy per time tile.
 * @author Watson
 */
#include "fleet/index.hpp"

#include <algorithm>
#include <atomic>
#include <future>

namespace conjkit::case_io::tracss {
Batch search(const Settings& settings, std::span<const Source> roster,
             std::span<const Slice> tracks, std::int64_t tile) {
    const fleet_minima::Request request{settings.options.request, !settings.volumes.empty(),
                                        settings.tile_ns};
    const auto index = fleet_minima::Search::make(request, roster, tracks, tile);
    if (!index)
        json::fail(Exit::input, "invalid fleet tile " + std::to_string(tile) + " (" +
                                    std::string(error_name(index.error())) + ")");
    std::atomic_size_t next{};
    const auto work = [&] {
        fleet_minima::Batch batch;
        for (;;) {
            const auto i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= index->size()) break;
            index->query(i, batch);
        }
        return batch;
    };
    std::vector<std::future<fleet_minima::Batch>> workers;
    for (std::size_t i = 1; i < std::min(settings.jobs, index->size()); ++i)
        workers.push_back(std::async(std::launch::async, work));
    std::vector<fleet_minima::Batch> parts;
    parts.push_back(work());
    for (auto& future : workers)
        parts.push_back(future.get());
    auto merged = fleet_minima::merge(std::move(parts), request.issue_limit);
    Batch result{std::move(merged.events), merged.refined, merged.unresolved, {}};
    for (const auto& issue : merged.issues)
        result.issues.push_back(
            json::obj({{"ids", json::list({json::q(issue.ids[0]), json::q(issue.ids[1])})},
                       {"begin_ns", json::q(std::to_string(issue.begin.tai_ns))},
                       {"end_ns", json::q(std::to_string(issue.end.tai_ns))},
                       {"reason", json::q(reason_name(issue.reason))}}));
    std::ranges::sort(result.issues);
    return result;
}
} // namespace conjkit::case_io::tracss
