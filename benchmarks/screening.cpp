/**
 * @file screening.cpp
 * @brief Time linear all-pairs search, shard execution and independent replay.
 * @author Watson
 */
#include <conjkit/shards.hpp>
#include <array>
#include <chrono>
#include <cstdio>
#include <optional>
#include <utility>
#include <vector>

namespace {
using namespace conjkit;
using Clock = std::chrono::steady_clock; ///< Monotonic phase timer.

/// @brief Time coincident tracks, with 100 m between groups in the sparse case.
/// @param count Even number of tracks.
/// @param dense Put every track at the origin.
/// @return True when both traversals recover the analytical count.
bool measure(std::size_t count, bool dense) {
    const std::array edges{0., 1.};
    std::vector<std::optional<CartesianState>> states(count);
    std::vector<fleet::Track> tracks;
    for (std::size_t i = 0; i < count; ++i) {
        states[i] = CartesianState{{dense ? 0. : 100. * (i / 2), 0., 0.}, {0., .125 * (i % 5), 0.}};
        tracks.push_back({i + 1, {&states[i], 1}});
    }
    const fleet::Plan plan{edges, tracks, screen::Sphere{1.}, {}};
    const auto pairs = count * (count - 1) / 2;
    const auto hits = dense ? pairs : count / 2;
    const auto context = digest::sha256("linear replay benchmark");
    const auto ms = [](auto dt) { return std::chrono::duration<double, std::milli>(dt).count(); };
    for (int trial = 0; trial <= 5; ++trial) {
        const auto start = Clock::now();
        const auto indexed = index::scan(plan);
        const auto scanned = Clock::now();
        const auto frozen = shards::Inventory::freeze(plan, context, (pairs + 15) / 16);
        if (!frozen) return false;
        const auto prepared = Clock::now();
        std::vector<shards::Packet> packets;
        for (std::size_t i = 0; i < frozen->size(); ++i) {
            auto packet = frozen->execute(*frozen->task(i));
            if (!packet) return false;
            packets.push_back(std::move(*packet));
        }
        const auto executed = Clock::now();
        const auto report = frozen->join(packets, shards::Audit::exhaustive);
        const auto verified = Clock::now();
        if (!indexed || indexed->coverage.hits != hits || indexed->coverage.total != pairs ||
            !report.classified() || report.received.hits != hits || report.required != pairs ||
            report.candidates.size() != hits || indexed->candidates.size() != hits)
            return false;
        if (trial)
            std::printf("%s,%zu,%d,%zu,%zu,%.6f,%.6f,%.6f,%.6f\n", dense ? "dense" : "sparse",
                        count, trial, pairs, hits, ms(scanned - start), ms(prepared - scanned),
                        ms(executed - prepared), ms(verified - executed));
    }
    return true;
}
} // namespace

/// @brief Emit CSV timings after one warm-up per data set.
/// @return Failure on any incorrect result.
int main() {
    std::puts("case,tracks,trial,pairs,hits,index_ms,freeze_ms,workers_ms,verify_ms");
    return measure(1200, false) && measure(300, true) ? 0 : 1;
}
