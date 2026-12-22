<!--
@file rescreen.md
@brief Ground comparison of complete candidate and dispersion trajectories against a fixed fleet.
@author Watson
-->

# Compare supplied trajectories

`rescreen::scan(plan, variants)` replaces one protected trajectory at a time
and checks the replacement against every secondary over the entire horizon.
Each input trajectory must already include all modeled motion. Conjkit
uses the supplied states directly, including for uncertain executions.

Use this interface for piecewise linear motion. For normalized ephemerides,
multiple visits per slab, one-sided states and reconstruction checks, use
[orbital re-screening](orbital_rescreen.md).

Link `conjkit::screening` and include `<conjkit/rescreen.hpp>`. The
[fleet index](fleet_index.md) plan must contain one protected object.

## Prepare the trajectories

Supply a common inertial frame, time origin, time scale and fixed screening
volume. Use meters, meters per second and seconds. Each left-endpoint state
defines constant velocity through the closed right endpoint. Split the
shared grid at changes in any trajectory. Supply both sides of a
discontinuity on adjacent slabs. Use an empty slot for a missing state.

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
secondary or omitted uncertainty.

## Additional reporting times

Use `rescreen::scan_split(plan, variants, times_s)` to divide the original
slabs at additional times in seconds. Times must fall within the closed
plan interval. The result sorts and deduplicates them together with the
original edges. Each trajectory still uses the original grid for its states.

At each new edge the calculation evaluates relative motion from the
original pair of states. Rounding two absolute positions separately can
erase a grazing contact when both have a large common offset. The split
scan bounds errors in the relative displacement and duration. It tests
every pair on every output slab. A miss against an enlarged volume proves
exclusion. A hit against a reduced volume proves contact. Intermediate
cases remain unresolved. These bounds cover arithmetic on the supplied
binary64 data only. The calculation requires rounding to nearest and
gradual underflow.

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

The standard `scan` sorts a private view of the catalog by object ID.
It calls `index::scan` once for the baseline and once per replacement on
the same grid, shape and secondaries. It joins sorted retained records with
the nominal records for each comparison. Storage grows with the full
retained inventory across all scenarios. The numerical assumptions and
pruning limits of the [fleet index](fleet_index.md) apply throughout.

Both comparisons cover only the supplied piecewise linear geometries.
They do not estimate collision probabilities or validate the scope of the
supplied uncertainty cases.

`tests/rescreen.cpp` compares counts, individual diagnostics and nominal
classifications with exhaustive `fleet::scan` runs for all three screening
volumes. Cases include changed catalog and variant order, a previously
pruned secondary, uncertain nominal history, shared endpoints, incomplete
trajectories and malformed study inputs.
