/**
 * @file replay_study.cpp
 * @brief Reconcile deterministic synthetic fleet jobs and recover a deliberately omitted contact.
 * @author Watson
 */
#include <conjkit/audit.hpp>
#include <conjkit/manifest.hpp>
#include <conjkit/shards.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace {
using namespace conjkit;
/// @brief Monotonic clock for local host timings.
using Clock = std::chrono::steady_clock;
/// @brief End of the four-second synthetic slab in TAI nanoseconds.
constexpr Instant end_time{4'000'000'000};

/// @brief Check a study invariant even in optimized builds.
/// @param passed Value of the invariant.
/// @param message Diagnostic if the invariant failed.
/// @throws std::runtime_error When the invariant failed.
void require(bool passed, const char* message) {
    if (!passed) throw std::runtime_error(message);
}

/// @brief Print a measured wall time in milliseconds.
/// @param label Operation name.
/// @param start Monotonic timestamp immediately before the operation.
void elapsed(std::string_view label, Clock::time_point start) {
    const auto ms = std::chrono::duration<double, std::milli>(Clock::now() - start);
    std::cout << label << "_ms=" << std::fixed << std::setprecision(3) << ms.count() << '\n';
}

/// @brief Canonicalize a complete synthetic manifest and verify its binary round trip.
/// @param count Number of objects in the declared population.
/// @return Receipt cutoff and manifest digest used by workers and both sides of the audit.
audit::Cutoff context(std::size_t count) {
    using manifest::Kind;
    manifest::Run run{{0}, {5'000'000'000}, {}};
    // These scenario descriptors stand in for archived artifacts in this synthetic workload.
    const std::pair<Kind, std::string> artifacts[]{
        {Kind::catalog, "consecutive IDs 1 through " + std::to_string(count)},
        {Kind::protected_set, "all unordered pairs in ascending ID order"},
        {Kind::ephemeris,
         "four seconds, pair g starts at (100g,0,0) and (100g-8,0.5,0), vx 0 and 4 SI"},
        {Kind::maneuvers, "no maneuvers"},
        {Kind::covariance, "no covariance evidence"},
        {Kind::frames_time, "synthetic inertial Cartesian, TAI origin 0 ns"},
        {Kind::radius, "no hard-body assessment"},
        {Kind::exclusions, "none"},
        {Kind::executable, "conjkit synthetic replay recipe v1"},
        {Kind::environment, "binary64 round to nearest, gradual underflow"},
        {Kind::screening, "closed sphere of radius 1 m at any time"},
        {Kind::reporting, "no external reports"},
        {Kind::methods, "linear index and exhaustive fleet verification"},
        {Kind::policy, "retain all candidates for monitoring without clearance"}};
    for (const auto& [kind, description] : artifacts)
        run.inputs.push_back({kind, 1, 0, {0}, {0}, end_time, digest::sha256(description)});
    const auto bytes = manifest::encode(run).value();
    const auto copy = manifest::decode(bytes).value();
    require(manifest::encode(copy).value() == bytes, "manifest round trip changed");
    return {copy.cutoff, digest::sha256(bytes)};
}

/// @brief Source storage with one slab per track and exact analytic closest approaches.
struct Fixture {
    std::array<double, 2> edges{0., 4.}; ///< One closed interval in seconds.
    std::vector<std::optional<CartesianState>>
        states;                       ///< Starting positions and velocities in SI units.
    std::vector<fleet::Track> tracks; ///< Ordered borrowed views of the source states.
    std::vector<audit::Label> labels; ///< Expected passing pairs with exact TAI time two seconds.

    /// @brief Populate separated two-object groups with one encounter per group.
    /// @param count Positive even number of objects.
    explicit Fixture(std::size_t count) : states(count) {
        for (std::size_t i = 0; i < count; i += 2) {
            const double x = 100. * static_cast<double>(i / 2);
            states[i] = CartesianState{{x, 0, 0}, {}};
            states[i + 1] = CartesianState{{x - 8., .5, 0}, {4., 0, 0}};
            const auto time = TcaWindow::point({2'000'000'000});
            labels.push_back({{i / 2 + 1, i + 1, i + 2, time}, false, false, {}});
        }
        for (std::size_t i = 0; i < count; ++i)
            tracks.push_back({i + 1, std::span(states).subspan(i, 1)});
    }
    /// @brief Freeze the same source inputs with a specified job width.
    /// @param cutoff Common dependency digest and receipt epoch.
    /// @param width Maximum pair count per task.
    /// @return Immutable fleet inventory.
    shards::Inventory freeze(const audit::Cutoff& cutoff, std::size_t width) const {
        return shards::Inventory::freeze({edges, tracks, screen::Sphere{1}, {}}, cutoff.population,
                                         width)
            .value();
    }
};

/// @brief Execute every job in order or in reverse, measuring the slowest complete worker call.
/// @param inventory Shared snapshot with one deterministic partition.
/// @param reverse Select descending submission order.
/// @return Responses in completion order.
std::vector<shards::Packet> dispatch(const shards::Inventory& inventory, bool reverse) {
    std::vector<shards::Packet> packets;
    packets.reserve(inventory.size());
    auto slowest = Clock::duration::zero();
    const auto start = Clock::now();
    for (std::size_t i = 0; i < inventory.size(); ++i) {
        const auto ordinal = reverse ? inventory.size() - i - 1 : i;
        const auto request = inventory.task(ordinal).value();
        const auto before = Clock::now();
        packets.push_back(inventory.execute(request).value());
        slowest = std::max(slowest, Clock::now() - before);
    }
    std::cout << "jobs=" << packets.size() << " reverse=" << reverse << ' ';
    elapsed("workers", start);
    std::cout << "slowest_worker_ms=" << std::chrono::duration<double, std::milli>(slowest).count()
              << '\n';
    return packets;
}

/// @brief Compare retained encounter windows with independently derived analytic labels.
/// @param cutoff Shared knowledge boundary and population.
/// @param fixture Original labeled synthetic data.
/// @param report Reconciled inventory to compare.
/// @return Association counts for all expected and observed events.
audit::Report compare_labels(const audit::Cutoff& cutoff, const Fixture& fixture,
                             const shards::Report& report) {
    std::vector<audit::Observation> observations;
    for (const auto& row : report.candidates) {
        require(row.status == fleet::Status::hit && row.pass && row.slab == 0,
                "unexpected retained geometry");
        const auto window = row.pass->closest_window;
        const auto lo = std::floor(std::nextafter(window.begin_s * 1.e9, -1.));
        const auto hi = std::ceil(std::nextafter(window.end_s * 1.e9, 1.e10));
        const auto time =
            TcaWindow::between({static_cast<std::int64_t>(lo)}, {static_cast<std::int64_t>(hi)})
                .value();
        observations.push_back({{observations.size() + 1, row.primary, row.secondary, time},
                                assessment::Priority::monitor,
                                false,
                                false,
                                false,
                                {}});
    }
    // A true hit must intersect the reference point. Outward rounding of
    // each endpoint to integral nanoseconds permits one nanosecond of width.
    std::vector<audit::Link> links;
    for (const auto& o : observations)
        links.push_back({(o.event.primary + 1) / 2, o.event.id});
    return audit::verify(cutoff, fixture.labels, cutoff, observations, {0, 2, 1, links}).value();
}

/// @brief Remove a hit and recompute the checksum, then independently detect and recover the loss.
/// @param inventory Authoritative requests and input snapshot.
/// @param[in,out] packets Worker replies in original order. The first response is replaced on
/// retry.
/// @param cutoff Original knowledge boundary.
/// @param fixture Exact labeled reference.
/// @return Exhaustively verified result after re-executing the affected ordinal.
shards::Report retry(const shards::Inventory& inventory, std::vector<shards::Packet>& packets,
                     const audit::Cutoff& cutoff, const Fixture& fixture) {
    auto& first = packets.front();
    require(!first.candidates.empty() && first.candidates.front().status == fleet::Status::hit,
            "missing injected target");
    first.candidates.erase(first.candidates.begin());
    --first.coverage.hits;
    ++first.coverage.outside;
    first.checksum = shards::fingerprint(first);
    const auto superficial = inventory.join(packets, shards::Audit::integrity);
    const auto missing = compare_labels(cutoff, fixture, superficial);
    require(superficial.reconciled() && missing.missed == 1 && !missing.complete(),
            "analytic audit failed to detect the omitted hit");
    const auto damaged = inventory.join(packets);
    require(!damaged.reconciled() && damaged.incomplete.size() == 1 && damaged.issues.size() == 1 &&
                damaged.issues.front().reason == shards::Problem::disagreement &&
                damaged.incomplete[0].begin_pair == first.task.begin_pair &&
                damaged.incomplete[0].end_pair == first.task.end_pair,
            "independent replay failed to quarantine damaged work");
    std::cout << "injected_omissions=" << missing.missed
              << " rejected_pairs=" << first.task.end_pair - first.task.begin_pair << '\n';
    first = inventory.execute(inventory.task(0).value()).value();
    const auto start = Clock::now();
    auto restored = inventory.join(packets);
    elapsed("exhaustive_join_after_retry", start);
    return restored;
}

/// @brief Exercise deterministic replay for a bounded sparse fleet.
/// @param stress Select 4,096 objects instead of 32.
void study(bool stress) {
    const auto start = Clock::now();
    const std::size_t count = stress ? 4096 : 32;
    const auto cutoff = context(count);
    const Fixture fixture(count);
    std::cout << "objects=" << count << " manifest=" << digest::hex(cutoff.population) << '\n';
    const auto primary = fixture.freeze(cutoff, stress ? 131072 : 37);
    auto packets = dispatch(primary, false);
    const auto forward = primary.join(packets, shards::Audit::integrity);
    require(forward.classified(), "forward delivery failed");
    std::ranges::reverse(packets);
    const auto reverse = primary.join(packets, shards::Audit::integrity);
    require(reverse.classified() && forward.checksum == reverse.checksum,
            "arrival order changed result");
    std::ranges::reverse(packets);
    const auto alternate = fixture.freeze(cutoff, stress ? 75001 : 19);
    const auto repartitioned = alternate.join(dispatch(alternate, true), shards::Audit::integrity);
    require(repartitioned.classified() && forward.checksum == repartitioned.checksum,
            "changed partition changed result");
    const auto final = retry(primary, packets, cutoff, fixture);
    require(final.classified() && forward.checksum == final.checksum, "retry changed result");
    const auto labels = compare_labels(cutoff, fixture, final);
    const auto& c = final.received;
    require(c.total == count * (count - 1) / 2 && c.hits == count / 2 &&
                c.outside + c.hits == c.total,
            "pair inventory incomplete");
    require(labels.complete() && labels.extra == 0 && labels.matched == count / 2,
            "incomplete final event set");
    std::cout << "pair_slabs=" << c.total << " pruned=" << c.pruned << " tested=" << c.tested
              << " outside=" << c.outside << " retained=" << final.candidates.size()
              << " unresolved=" << c.unresolved << " faults=" << c.faults << " gaps=" << c.missing
              << '\n'
              << "matched=" << labels.matched << " missed=" << labels.missed
              << " extra=" << labels.extra << " recall=" << labels.recall().value()
              << " checksum=" << digest::hex(final.checksum) << '\n';
    elapsed("study", start);
}
} // namespace

/**
 * @brief Run the default regression case or the bounded stress workload.
 * @param argc Number of command-line arguments, including the executable name.
 * @param argv Optional --stress argument selects the larger fleet.
 * @return Zero for a verified retry, one for a failed check, two for invalid arguments.
 */
int main(int argc, char** argv) try {
    if (argc > 2 || (argc == 2 && std::string_view(argv[1]) != "--stress")) {
        std::cerr << "Usage: replay_study [--stress]\n";
        return 2;
    }
    study(argc == 2);
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
