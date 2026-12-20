/**
 * @file shards.cpp
 * @brief Check distributed fleet coverage against exhaustive screening and damaged responses.
 * @author Watson
 */
#include <conjkit/shards.hpp>

#include "reporting/check.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::shards;

/// @brief Six objects with unordered IDs, shared-boundary hits, missing and invalid states.
struct Example {
    std::array<double, 4> edges{2., 4., 5., 10.}; ///< Slab boundaries in seconds.
    std::array<std::array<std::optional<CartesianState>, 3>, 6> states{}; ///< Source states.
    std::array<fleet::Track, 6> tracks{}; ///< Original orientation order.

    /// @brief Initialize three independent slabs of mixed motions.
    Example() {
        for (std::size_t i = 0; i < tracks.size(); ++i) {
            tracks[i] = {100 - i, states[i]};
            for (std::size_t j = 0; j < states[i].size(); ++j)
                states[i][j] = CartesianState{{4. * i, 0, 0}, {-double(i * j), 0, 0}};
        }
        states[3][1].reset();
        states[2][0] = CartesianState{{0.6, 0.8, 0}, {}};
        states[4][2] = CartesianState{{0, 0, 0}, {std::numeric_limits<double>::infinity(), 0, 0}};
    }
    /// @brief Construct a borrowed fleet plan.
    /// @return All-pair query with a one-meter sphere.
    fleet::Plan plan() const { return {edges, tracks, screen::Sphere{1}, {}}; }
};

/**
 * @brief Execute the complete manifest, checking each work descriptor.
 * @param inventory Frozen catalog and shard policy.
 * @return Responses in reverse order of submission.
 */
std::vector<Packet> run(const Inventory& inventory) {
    std::vector<Packet> packets;
    std::size_t cursor = 0;
    for (std::size_t i = 0; i < inventory.size(); ++i) {
        auto task = inventory.task(i);
        CHECK(task && task->ordinal == i && task->begin_pair == cursor);
        if (!task) break;
        CHECK(task->end_pair > task->begin_pair);
        cursor = task->end_pair;
        auto packet = inventory.execute(*task);
        CHECK(packet && packet->checksum == fingerprint(*packet));
        if (packet) packets.push_back(std::move(*packet));
    }
    CHECK(!inventory.task(inventory.size()));
    std::ranges::reverse(packets);
    return packets;
}

/// @brief Compare all roles and block sizes with a single exhaustive traversal.
void differential() {
    const Example example;
    const auto context = digest::sha256("frame, epoch, algorithm and catalog revision");
    for (const auto& shape : std::array<screen::Volume, 3>{
             screen::Sphere{1}, screen::Box{{1, 2, 3}}, screen::Ellipsoid{{1, 5, 3}}}) {
        auto plan = example.plan();
        plan.volume = shape;
        for (std::size_t focus = 0; focus <= plan.tracks.size(); ++focus) {
            if (focus != 0) plan.protected_id = plan.tracks[focus - 1].id;
            std::vector<fleet::Record> rows(45);
            const auto page = fleet::scan(plan, 0, rows);
            CHECK(page && page->total == page->used);
            if (!page) continue;
            rows.resize(page->used);
            std::erase_if(rows,
                          [](const auto& row) { return row.status == fleet::Status::outside; });
            std::optional<digest::Hash> expected;
            for (std::size_t width : std::array<std::size_t, 6>{
                     1, 2, 4, 7, 15, std::numeric_limits<std::size_t>::max()}) {
                auto inv = Inventory::freeze(plan, context, width);
                CHECK(inv);
                if (!inv) return;
                auto packets = run(*inv);
                for (auto audit : {Audit::integrity, Audit::exhaustive}) {
                    auto report = inv->join(packets, audit);
                    CHECK(report.reconciled());
                    CHECK(report.incomplete.empty() && report.issues.empty());
                    CHECK(report.required == page->total && report.received.total == page->used);
                    CHECK(report.received.outside == page->outside &&
                          report.received.hits == page->hits);
                    CHECK(report.received.faults == page->faults &&
                          report.received.missing == page->missing);
                    CHECK(report.received.unresolved == page->unresolved);
                    CHECK(report.received.tested + report.received.pruned == page->total);
                    CHECK(report.classified() ==
                          (page->missing + page->faults + page->unresolved == 0));
                    CHECK(report.candidates.size() == rows.size());
                    if (report.candidates.size() != rows.size()) return;
                    for (std::size_t i = 0; i < rows.size(); ++i) {
                        const auto& actual = report.candidates[i];
                        CHECK(actual.primary == rows[i].primary &&
                              actual.secondary == rows[i].secondary);
                        CHECK(actual.slab == rows[i].slab && actual.status == rows[i].status);
                    }
                    if (expected) CHECK(report.checksum == *expected);
                    expected = report.checksum;
                    std::ranges::reverse(packets);
                }
            }
        }
    }
}

/**
 * @brief Assert rejection of at least one damaged shard with the expected cause.
 * @param report Coordinator output.
 * @param reason Expected reconciliation issue.
 */
void rejected(const Report& report, Problem reason) {
    CHECK(!report.reconciled() && !report.classified());
    CHECK(std::ranges::find(report.issues, reason, &Issue::reason) != report.issues.end());
    CHECK(!report.incomplete.empty());
    std::size_t count = 0;
    for (const auto& gap : report.incomplete) {
        CHECK(gap.end_pair > gap.begin_pair);
        count += 3 * (gap.end_pair - gap.begin_pair);
    }
    CHECK(count + report.received.total == report.required);
}

/// @brief Detect omissions, duplicates, skewed ranges, stale snapshots and modified contents.
void damage() {
    Example example;
    auto plan = example.plan();
    const auto context = digest::sha256("rev1");
    const auto inv = Inventory::freeze(plan, context, 4).value();
    auto packets = run(inv);
    CHECK(packets.size() == 4);
    const auto baseline = inv.join(packets);
    CHECK(baseline.reconciled() && !baseline.classified());
    rejected(inv.join({}), Problem::missing);
    auto partial = std::span(packets).subspan(1, 2);
    const auto gaps = inv.join(partial);
    rejected(gaps, Problem::missing);
    CHECK(gaps.incomplete.size() == 2);
    CHECK(gaps.incomplete.front().begin_pair == 0 && gaps.incomplete.front().end_pair == 4);
    CHECK(gaps.incomplete.back().begin_pair == 12 && gaps.incomplete.back().end_pair == 15);
    auto copy = packets;
    copy.front() = copy.back();
    auto duplicated = inv.join(copy);
    rejected(duplicated, Problem::duplicate);
    rejected(duplicated, Problem::missing);
    copy = packets;
    ++copy[0].task.ordinal;
    rejected(inv.join(copy), Problem::unexpected);
    copy = packets;
    --copy[0].task.begin_pair;
    rejected(inv.join(copy), Problem::wrong_range);
    CHECK(!inv.execute(copy[0].task));
    copy = packets;
    copy[1].task.snapshot[0] ^= 1;
    rejected(inv.join(copy), Problem::stale);
    CHECK(!inv.execute(copy[1].task));
    copy = packets;
    ++copy[1].coverage.hits;
    rejected(inv.join(copy), Problem::corrupt);
    copy[1].checksum = fingerprint(copy[1]);
    rejected(inv.join(copy), Problem::invalid_content);
    copy = packets;
    auto& p = copy.back();
    CHECK(p.candidates.size() >= 2);
    if (p.candidates.size() < 2) return;
    p.candidates[1] = p.candidates[0];
    p.checksum = fingerprint(p);
    rejected(inv.join(copy), Problem::invalid_content);
    copy = packets;
    copy.back().candidates.front().slab = 3;
    copy.back().checksum = fingerprint(copy.back());
    rejected(inv.join(copy), Problem::invalid_content);
    copy = packets;
    auto& lost = copy.back();
    auto hit = std::ranges::find(lost.candidates, fleet::Status::hit, &fleet::Record::status);
    CHECK(hit != lost.candidates.end());
    if (hit == lost.candidates.end()) return;
    lost.candidates.erase(hit);
    --lost.coverage.hits;
    ++lost.coverage.outside;
    lost.checksum = fingerprint(lost);
    CHECK(inv.join(copy, Audit::integrity).reconciled());
    rejected(inv.join(copy, Audit::exhaustive), Problem::disagreement);

    // Changes after freezing affect only newly frozen inventories.
    example.states[0][0]->position_m[2] = -0.;
    CHECK(inv.join(run(inv)).checksum == baseline.checksum);
    rejected(Inventory::freeze(plan, context, 4)->join(packets), Problem::stale);
    example.states[0][0]->position_m[2] = 0.;
    rejected(Inventory::freeze(plan, digest::sha256("rev2"), 4)->join(packets), Problem::stale);
    plan.volume = screen::Sphere{2};
    rejected(Inventory::freeze(plan, context, 4)->join(packets), Problem::stale);
    plan.protected_id = 98;
    rejected(Inventory::freeze(plan, context, 4)->join(packets), Problem::stale);
}

/// @brief Cross the exhaustive replay page limit with gaps and retained rows in later pages.
void long_timelines() {
    std::vector<double> edges(522);
    std::vector<std::optional<CartesianState>> a(521, CartesianState{});
    std::vector<std::optional<CartesianState>> b(521, CartesianState{{5, 0, 0}, {}});
    for (std::size_t i = 0; i < edges.size(); ++i)
        edges[i] = static_cast<double>(i);
    b[255].reset();
    b[256] = a[0];
    b[520] = a[0];
    const std::array tracks{fleet::Track{3, a}, fleet::Track{1, b}, fleet::Track{2, a}};
    const auto inv =
        Inventory::freeze({edges, tracks, screen::Sphere{1}, {}}, digest::sha256("long"), 2)
            .value();
    const auto report = inv.join(run(inv));
    CHECK(report.reconciled() && report.required == 1563);
    CHECK(report.received.missing == 2 && report.received.hits == 525);
    CHECK(report.candidates.back().slab == 520);
}

/// @brief Guard invalid plans, missing metadata, empty responses and zero-length shards.
void validation() {
    Example example;
    auto plan = example.plan();
    const auto context = digest::sha256("rev1");
    CHECK(!Report{}.reconciled());
    CHECK(!Inventory::freeze(plan, context, 0));
    CHECK(!Inventory::freeze(plan, {}, 5));
    example.tracks[0].id = 0;
    CHECK(!Inventory::freeze(plan, context, 5));
    example.tracks[0].id = 100;
    plan.tracks = plan.tracks.first(2);
    const auto inv = Inventory::freeze(plan, context, 1).value();
    auto packets = run(inv);
    auto report = inv.join(packets);
    CHECK(report.classified() && report.received.total == 3);
    auto extraneous = packets[0];
    extraneous.task.ordinal = std::numeric_limits<std::size_t>::max();
    packets.push_back(extraneous);
    report = inv.join(packets);
    CHECK(!report.reconciled() && report.received.total == 3);
    CHECK(report.issues.size() == 1 && report.issues.front().reason == Problem::unexpected);
}
} // namespace

/**
 * @brief Run distributed coverage regression checks.
 * @return Zero when every check passes.
 */
int main() {
    differential();
    damage();
    long_timelines();
    validation();
    return finish();
}
