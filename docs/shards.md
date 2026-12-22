<!--
@file shards.md
@brief Deterministic ground fleet dispatch, verification and incomplete coverage.
@author Watson
-->

# Fleet shards

`shards::Inventory` divides a [linear fleet screen](fleet_index.md) among
workers. Each worker screens every closed slab of each assigned pair.
Pair order and primary orientation follow `fleet::scan`. In all-pairs
mode, reordering the tracks changes the snapshot and can reverse roles.

Include `<conjkit/shards.hpp>` and link `conjkit::screening`.

For normalized, bounded product histories with changing shape profiles,
use [bounded orbital workers](orbital_shards.md). The bounded overload
retains all pair-slabs, exclusion evidence and visit diagnostics.

## Coordinator and workers

1. Compute a nonzero SHA-256 context digest from a versioned canonical
   manifest of external dependencies. Include the run and catalog revision,
   information cutoff, frame, time scale and origin, build, floating-point
   environment and screening profile. Append any policy or provenance
   changes that should invalidate prior work.
2. Call `shards::Inventory::freeze(plan, context, pairs_per_shard)`. The
   inventory validates and copies the catalog, time grid and state slots.
   Its read-only storage is shared across copies. Workers can freeze
   independent copies from identical source data.
3. Dispatch `*inventory.task(i)` for each index below `inventory.size()`.
   The requested pair range is half-open. Pair indices are zero-based.
   Workers call `inventory.execute(task)` after verifying their dependencies.
   Keep the complete response or record the job failure externally.
4. Pass responses in any arrival order to `inventory.join(packets)`.
   Inspect `issues` and `incomplete` before interpreting accepted geometry.
   Failed jobs can be retried by ordinal. Submit a new complete response
   set for reconciliation. Hold conflicting responses for investigation.

The coordinator accepts only an exact range match and a single valid
response for each ordinal. It rejects all copies of a duplicated ordinal,
including byte-identical copies. A missing diagnostic identifies the
first ordinal in a consecutive missing run. `incomplete` coalesces all
unaccepted pair ranges. The required pair-slab count equals
`received.total` plus the total uncovered pair count times the number of
slabs. An unsolicited extra ordinal invalidates reconciliation even when
all required work arrived. Rejected packets remain in the caller's input.
Archive them independently.

`reconciled()` means all scheduled work was accepted without anomalies.
`classified()` further requires zero state gaps, faults and unresolved
geometry. Both can be true when there are hits. Neither grants clearance.
The retained list contains every accepted non-outside record. Two closed
slabs can both contain a shared endpoint. Preserve the slab keys when
associating physical events.

## Trust and replay

By default, `Audit::exhaustive` replays every submitted pair-slab with
the exhaustive kernel on the original inputs. It compares the digest of
all retained diagnostics, including exact binary64 values, against the
submitted records. It detects a worker that drops a hit and recomputes a
self-consistent response checksum. Pruning and testing counts are checked
for internal consistency. Exhaustive replay does not reconstruct the
worker's pruning decisions. Both paths share the linear geometry kernel.

`Audit::integrity` skips numerical replay. It checks the snapshot, assigned
range, response checksum, accounting, ordered unique pair-slab keys and
diagnostic structure. Use only with trusted workers and an appropriate
validation process. SHA-256 alone cannot authenticate a sender or exclude
a deliberately recomputed false result. Both modes require the strict
floating-point conditions of the fleet index.

The snapshot covers context, selected primary, shape, grid and ordered
catalog with every ID, present flag and supplied state component. The
request and worker checksum also cover the exact assignment. The joined
checksum covers the snapshot, full counters, retained results and any
unaccepted ranges or issues. Changing the shard width leaves the joined
checksum unchanged for complete results. Store the verification mode and
partition policy alongside the result. The checksum omits audit mode.

The v1 encodings use distinct ASCII domains, unsigned 64-bit big-endian
integer fields, exact binary64 bits, fixed 32-byte hash values and explicit
presence flags. The canonical field sequence is implemented by
`screening/indexing/shards.cpp`. Use streams shorter than 2^61 bytes. A transport must
preserve all bits, including signed zero and any invalid state payloads.
No transport, scheduler, authorization, timeouts or durable storage is
provided here.

## Cost and evidence

Storage scales with the frozen inputs, received responses and retained
exceptions. Pair offsets use a per-primary prefix table. No per-pair
dispatch array is constructed. Each worker processes contiguous
single-primary runs with `index::scan`. This scans bounds for every
requested pair, which can cost more than a global all-pairs sweep.
Exhaustive verification performs one complete kernel traversal with
temporary pages of at most 256 records. Allocation failures propagate.

[Tests](../tests/shards.cpp) compare worker results with exhaustive
screening across roles, three shapes, unsorted inputs, several partition
widths and reversed arrival order. They also cover gaps, invalid states,
stale or overlapping assignments, altered packets with recomputed checksums
and replay page boundaries.
