<!--
@file orbital_shards.md
@brief Reproduce, audit and retry complete distributed orbital pair inventories.
@author Watson
-->

# Bounded orbital workers

`shards::Inventory::freeze` assigns complete pair timelines to workers.
Supply a [bounded orbital plan](orbital_fleet.md), a nonzero digest of the
current analysis manifest and a positive maximum number of pairs per job.
The returned `BoundedInventory` owns copies of the normalized ledger and
volume profile. Worker handles share these immutable copies.

Link `conjkit::orbital_shards` and include `<conjkit/orbital_shards.hpp>`.

```cpp
using namespace conjkit;
auto inventory = shards::Inventory::freeze(plan, manifest_hash, width);
if (!inventory) return false;
std::vector<shards::BoundedPacket> packets;
for (std::size_t i = 0; i < inventory->size(); ++i) {
    auto task = inventory->task(i);
    if (!task) return false;
    auto packet = inventory->execute(*task);
    if (!packet) return false;
    packets.push_back(std::move(*packet));
}
auto report = inventory->join(packets);
return report.qualified();
```

Each task covers a nonempty half-open range of pair ordinals. A protected
role comes first and is compared with all remaining objects in source
order. All-pairs ordinals traverse the upper triangle of source order by
row. The job snapshot binds the partition width, external context and
geometric snapshot. The latter binds original sources, normalization and
the actual restricted controls, error bounds, shape paths, frame, timing,
roles, method revision and numerical work limits. A changed version
requires a new inventory. Repeated calls to `execute` with the same task
use the same frozen inputs and canonical field order.

## Coordinator checks

Packets carry all pair timelines, including separated and unresolved
intervals. The coordinator rejects unexpected, stale, duplicated,
misaligned, corrupt or structurally incomplete responses and recomputes
coverage counts. Checks include source identities, order, cell partitions,
one-sided boundary ownership, candidate ranges and numerical margins.
Rejected or absent work remains visible in `issues` and `incomplete`.
A duplicate invalidates every response for that ordinal. Retry rejected
jobs from the original assignment and submit exactly one valid packet per
ordinal in the next complete join.

By default, `Audit::exhaustive` repeats the indexed calculation and
compares every field. It also scans every slab, including those the index
pruned, and compares each pair-slab classification. Investigate any
disagreement. Both traversals share the same fine geometry kernel.

`Audit::integrity` checks packet structure and integrity only. An omitted
contact replaced by plausible outside geometry and a recomputed checksum
can survive this weaker check.

| Predicate | Required evidence |
| --- | --- |
| `reconciled()` | One accepted response per job and no missing pair range or issue |
| `classified()` | Reconciliation and definite any-contact dispositions with confirmed candidate visits |
| `qualified()` | Classification, exhaustive replay and no unresolved contact cell stopped early by a node or depth limit |

Qualification covers the modeled geometry. Probability bounds and
operational approval require separate evidence. To compare a qualified
external retry with an existing campaign screen, call
`shards::matches(report, manifest_hash, study)`. Every
diagnostic, cell and visit must agree. A changed manifest, source reissue,
sweep, method or budget prevents reuse.

## Record identity

`shards::canonical(packet)` returns the exact binary payload covered by
`fingerprint(packet)`. It excludes the checksum. The domain prefix is
`conjkit.orbital-shards.packet.v1`. Each integer, size, discriminator and
optional tag uses eight big-endian bytes. Real numbers preserve their
binary64 bits. Hash fields use 32 raw bytes. Each variable-size range
starts with its count. The payload preserves the task, geometric study,
source and version identities, coverage, records and all schedule fields.
The inventory, study and report have independent versioned digest domains.
Existing linear records retain their separate format.

Neither checksums nor reconstruction of payload bytes authenticate a
sender. Keep the original manifest, source artifacts, executable, numerical
environment and job assignments. Authenticate transport independently
when required. The host APIs accept typed packets and leave transport,
parsing, storage and resource limits to the caller. The coordinator
retains all accepted timelines, even for a sparse catalog, and repeats
calculations during qualification. Measure memory use and replay time
on the intended workload.

## Tests

```sh
cmake -S . -B build/workers -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/workers --target test_orbital_shards test_shards
ctest --test-dir build/workers --output-on-failure -R '^conjkit\.(orbital_shards|shards)$'
```

These tests include byte-identical retries, different partition widths,
reordered responses, missing and duplicate assignments, stale contexts,
geometry and profile changes, a known circular encounter, an uncovered
interval and a plausible omission with a recomputed digest.
