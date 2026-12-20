<!--
@file rescreen.md
@brief Ground comparison of complete candidate and dispersion trajectories against a fixed fleet.
@author Watson
-->

# Candidate and dispersion re-screening

`rescreen::scan(plan, variants)` replaces one protected trajectory at a time
and checks the replacement against every secondary over the entire horizon.
A maneuver can introduce contact with a secondary that the nominal screen
excluded. Supply the complete candidate and dispersion trajectories,
including any modeled burns.

Use this interface for piecewise linear motion. For normalized ephemerides,
multiple visits per slab, one-sided burns and reconstruction checks, use
[orbital re-screening](orbital_rescreen.md).

Link `conjkit::rescreen` and include `<conjkit/rescreen.hpp>`. The
[fleet index](index.md) plan must contain one protected object.

## Prepare the trajectories

Supply a common inertial frame, time origin, time scale and fixed screening
volume. Use meters, meters per second and seconds. Each left-endpoint state
defines constant velocity through the closed right endpoint. Split the
shared grid at changes in any trajectory, including execution times. Supply
pre-maneuver and post-maneuver states for every variant. Use an empty slot
for a missing state. Slots in adjacent slabs are independent, which allows
the caller to supply both sides of a discontinuity.

A variant ID must be nonzero and unique across the study. It belongs to a
separate namespace from object IDs. Leave `candidate_id` empty for a
candidate. For a dispersion, set it to the ID of a candidate in this study.
A dispersion may precede its candidate and must supply its own complete
trajectory. Every comparison uses the original nominal geometry, even for a
dispersion. A dispersion's parent ID only records its association.

For example, with `plan.protected_id` equal to 16 and two arrays of
`std::optional<conjkit::CartesianState>` on the plan grid, a study can
use these variants.

```cpp
const std::array alternatives{
    conjkit::rescreen::Variant{42, {}, {16, candidate_states}},
    conjkit::rescreen::Variant{101, 42, {16, dispersed_states}},
};
const auto study = conjkit::rescreen::scan(plan, alternatives);
```

All spans must remain valid and unchanged throughout the call. The result
owns the grid, shape, IDs, summaries and retained records. Archive the input
states and provenance separately for replay. The function can check slot
counts but cannot detect a misaligned epoch, incorrect frame, omitted
secondary or unmodeled maneuver uncertainty.

## Interpret the result

An unsuccessful study returns a structural `rescreen::Error` or
`fleet::Error` in `study.error()`. The scan rejects empty studies, invalid
IDs, invalid parent references and replacements with the wrong protected
object or number of slots. Allocation and container length exceptions
propagate. No partial study is returned.

A successful study can contain gaps, faults and unresolved contacts. Inspect
`nominal.coverage` and each variant's `coverage`. For every run the total
equals the number of secondary IDs times the number of slabs. Only proven
outside rows are omitted from the detailed records.

- `total = tested + pruned = outside + hits + unresolved + missing + faults`
- `nominal.candidates` contains all retained nominal records.
- `variants` follows input order. Each `retained` list contains all
  replacement records except proven misses.
- Both kinds of list are ordered by slab and then secondary ID. Times in a
  pass are offsets in seconds from `edges_s[record.slab]`.

Each retained row carries the original disposition for the same protected
ID, secondary ID and slab. A hit in a different slab for the same object
does not affect this comparison.

| Replacement | Nominal | Change |
| --- | --- | --- |
| Hit | Outside | `introduced_hit` |
| Hit | Hit | `repeated_hit` |
| Hit | Gap, fault or unresolved | `unknown_history` |
| Gap, fault or unresolved | Any | `unconfirmed` |

`new_hits` counts only `introduced_hit` rows. A single contact spanning
a shared endpoint may count twice. A contact that shifts within the same
slab still counts as repeated. Determining physical event identity requires
additional analysis. Check repeated contacts and missing coverage even
when `new_hits` is zero.

## Method and limits

The ground implementation sorts a private view of the catalog by object ID.
It calls `index::scan` once for the baseline and once per replacement on
the same grid, shape and secondaries. It joins sorted retained records with
the nominal records for each comparison. Storage grows with the full
retained inventory across all scenarios. The numerical assumptions and
pruning limits of the [fleet index](index.md) apply throughout.

This comparison covers only the supplied piecewise linear geometries.
It does not generate maneuvers, propagate dynamics, validate dispersion
coverage, estimate collision probabilities or authorize an action.
Operational use requires independent validation, risk evaluation and
release checks.

`tests/rescreen.cpp` compares counts, individual diagnostics and nominal
classifications with exhaustive `fleet::scan` runs for all three screening
volumes. Cases include changed catalog and variant order, a previously
pruned secondary, uncertain nominal history, shared endpoints, incomplete
trajectories and malformed study inputs.
