/**
 * @file orbital_shards.cpp
 * @brief Test deterministic bounded inventory replay, corruption, stale sources and omissions.
 * @author Watson
 */
#include <conjkit/orbital_shards.hpp>
#include "orbital_controls.hpp"

namespace {
using namespace orbital_test;
using namespace conjkit::shards;
using orbital_fleet::Plan;

/// @brief External revision set for one immutable inventory.
constexpr digest::Hash context{11, 12, 13};
/// @brief Screening options in seconds with a per-slab refinement bound.
constexpr screen::RefinementOptions budget{1e-4, 40, 8191};
/// @brief Uniform 1 km screening profile.
const schedule::Sweep sphere{screen::Sphere{1000.}, screen::Sphere{1000.}};

/// @brief Run all tasks once while preserving each response.
/// @param inventory Frozen full pair timelines.
/// @return Packets in request order.
std::vector<BoundedPacket> results(const BoundedInventory& inventory) {
    std::vector<BoundedPacket> packets;
    for (std::size_t i = 0; i < inventory.size(); ++i) {
        const auto request = inventory.task(i).value();
        packets.push_back(inventory.execute(request).value());
        CHECK(fingerprint(packets.back()) == packets.back().checksum);
        CHECK(digest::sha256(canonical(packets.back())) == packets.back().checksum);
    }
    CHECK(!inventory.task(inventory.size()));
    return packets;
}

/// @brief Require rejection of a shard and preservation of its uncovered range.
/// @param report Coordinator result.
/// @param reason Expected discrepancy.
void rejected(const BoundedReport& report, Problem reason) {
    CHECK(!report.reconciled() && !report.classified() && !report.qualified());
    CHECK(!report.incomplete.empty());
    CHECK(std::ranges::find(report.issues, reason, &Issue::reason) != report.issues.end());
    std::size_t missing = 0;
    for (const auto& gap : report.incomplete)
        missing += gap.end_pair - gap.begin_pair;
    CHECK(report.study.coverage.total + 2 * missing == report.required);
}

/// @brief Capture a snapshot from temporary source and sweep storage.
/// @return Owned immutable plan and task partition.
BoundedInventory freeze_local() {
    const auto ledger = orbit();
    const std::array<std::optional<schedule::Sweep>, 2> shapes{sphere, sphere};
    return Inventory::freeze(Plan{ledger, shapes, volume_id, budget}, context, 1).value();
}

/// @brief Replay all pair roles at different partition widths against the known circular truth.
void controls() {
    const auto ledger = orbit();
    std::array<std::optional<schedule::Sweep>, 2> shapes{sphere, sphere};
    for (auto id : {0u, 10u, 20u}) {
        Plan plan{ledger, shapes, volume_id, budget};
        if (id) plan.protected_id = id;
        const auto original = orbital_fleet::scan(plan).value();
        for (auto width : {1u, 2u, 7u}) {
            const auto inventory = Inventory::freeze(plan, context, width).value();
            auto packets = results(inventory);
            const auto report = inventory.join(packets);
            CHECK(report.reconciled() && report.classified() && report.qualified());
            CHECK(report.required == (id ? 4 : 6));
            CHECK(matches(report, context, original));
            CHECK(!matches(report, {1}, original));
            CHECK(report.study.pairs.size() == original.pairs.size());
            CHECK(report.study.snapshot == original.snapshot && report.study.coverage.hits == 1);
            CHECK(report.study.coverage.outside == report.required - 1);
            const auto& detail = report.study.pairs.at(0).detail;
            CHECK(!detail.unavailable && detail.visits.size() == 1 &&
                  detail.visits.at(0).confirmed);
            CHECK(120. * detail.cells.at(detail.visits.at(0).first_cell).begin_fraction <= 119.9);
            CHECK(120. * detail.cells.at(detail.visits.at(0).end_cell - 1).end_fraction >= 119.9);
            std::ranges::reverse(packets);
            CHECK(report.checksum == inventory.join(packets).checksum);
            const auto fast = inventory.join(packets, Audit::integrity);
            CHECK(fast.reconciled() && fast.classified() && !fast.qualified());
        }
    }
    const Plan p{ledger, shapes, volume_id, budget};
    CHECK(!Inventory::freeze(p, {}, 1));
    CHECK(!Inventory::freeze(p, context, 0));
    shapes[0].reset();
    const auto incomplete = Inventory::freeze(p, context, 1).value();
    const auto missing = incomplete.join(results(incomplete));
    CHECK(missing.reconciled() && !missing.classified() && !missing.qualified());
    CHECK(missing.study.coverage.missing == 3);
}

/// @brief Exercise duplicate, missing, stale, altered, forged and retried work.
void packet_faults() {
    const auto inventory = freeze_local();
    const auto packets = results(inventory);
    const auto valid = inventory.join(packets);
    CHECK(valid.qualified() && packets.size() == 3);
    auto broken = packets;
    broken.erase(broken.begin() + 1);
    rejected(inventory.join(broken), Problem::missing);
    broken.push_back(inventory.execute(*inventory.task(1)).value());
    CHECK(canonical(broken.back()) == canonical(packets[1]));
    CHECK(inventory.join(broken).checksum == valid.checksum);
    broken.push_back(broken.front());
    rejected(inventory.join(broken), Problem::duplicate);
    broken = packets;
    broken[0].task.snapshot[0] ^= 1;
    CHECK(!inventory.execute(broken[0].task));
    rejected(inventory.join(broken), Problem::stale);
    broken = packets;
    ++broken[0].task.end_pair;
    CHECK(!inventory.execute(broken[0].task));
    rejected(inventory.join(broken), Problem::wrong_range);
    broken = packets;
    broken[0].study.pairs.at(0).detail.visits.at(0).confirmed = false;
    rejected(inventory.join(broken), Problem::corrupt);
    broken = packets;
    broken[0].study.pairs.clear();
    broken[0].checksum = fingerprint(broken[0]);
    rejected(inventory.join(broken), Problem::invalid_content);

    // Replace a real hit with the complete plausible geometry of a disjoint pair.
    // The substituted cells, boundaries, certificates, visit count and counters agree.
    broken = packets;
    auto& edited = broken[0].study;
    const auto& outside = packets[1].study;
    edited.pairs.at(0).detail = outside.pairs.at(0).detail;
    edited.pairs.at(0).records = outside.pairs.at(0).records;
    edited.coverage = outside.coverage;
    broken[0].checksum = fingerprint(broken[0]);
    const auto fast = inventory.join(broken, Audit::integrity);
    CHECK(fast.reconciled() && !fast.qualified() && !fast.study.coverage.hits);
    rejected(inventory.join(broken), Problem::disagreement);
    broken[0] = inventory.execute(*inventory.task(0)).value();
    CHECK(canonical(broken[0]) == canonical(packets[0]));
    CHECK(inventory.join(broken).checksum == valid.checksum);
}

/// @brief Bind source identity, roles, actual volume fields, method budget and external context.
void stale() {
    const auto original = freeze_local();
    const auto packets = results(original);
    const auto ledger = orbit();
    std::array<std::optional<schedule::Sweep>, 2> shapes{sphere, sphere};
    Plan plan{ledger, shapes, volume_id, budget};
    auto reject = [&](const Plan& p, digest::Hash hash = context) {
        auto other = Inventory::freeze(p, hash, 1).value();
        rejected(other.join(packets), Problem::stale);
        CHECK(canonical(other.execute(*other.task(0)).value()) != canonical(packets[0]));
    };
    reject(plan, {12});
    ++plan.options.max_nodes;
    reject(plan);
    plan.options = budget;
    plan.volume_profile[2] = 1;
    reject(plan);
    plan.volume_profile = volume_id;
    shapes[1]->dimension_error_m = .001;
    reject(plan);
    shapes[1] = sphere;
    shapes[0]->end_frame = {.5, .5, .5, .5};
    reject(plan);
    shapes[0] = sphere;
    const auto shifted = orbit(120, 119.91);
    reject({shifted, shapes, volume_id, budget});
    const auto reversed = orbit(120, 119.9, true);
    reject({reversed, shapes, volume_id, budget});
    const auto protected_plan =
        Inventory::freeze({ledger, shapes, volume_id, budget, 10}, context, 1).value();
    CHECK(!protected_plan.join(packets).reconciled());
}
} // namespace

/// @brief Run complete, damaged and stale bounded inventory tests.
/// @return Zero when every assertion passes.
int main() {
    controls();
    packet_faults();
    stale();
    return finish();
}
