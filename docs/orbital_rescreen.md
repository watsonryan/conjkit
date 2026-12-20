<!--
@file orbital_rescreen.md
@brief Associate one-sided orbital visits and invalidate campaigns when their inputs change.
@author Watson
-->

# Orbital re-screening

`rescreen::bounded` compares supplied nominal, candidate, dispersion
and reconstructed trajectories against the same secondary catalog.
Each trajectory must already include its modeled maneuvers. A geometric
comparison can identify changed visits, but it cannot determine whether
a burn occurred.

Include `<conjkit/orbital_rescreen.hpp>` and link `conjkit::orbital_rescreen`.
For piecewise linear inputs, use [linear re-screening](rescreen.md).

## Freeze the campaign

Start from an authoritative catalog, scenario inventory and run manifest
at the cutoff. Resolve the protected object and the independent versions
of every required source. Include product issuances and cancellations,
orbit determination and covariance changes, recorded maneuvers and actual
reconstructions, time and frame data, volume choices, numerical methods,
budgets and policies in the corresponding manifest artifacts. Preserve
the raw products. The library cannot detect an update omitted from both
the caller's declared requirements and the manifest.

Use `trajectory::normalize` for the complete nominal and each complete
replacement catalog. File inputs require strictly increasing epochs,
including across segments. For an instantaneous velocity jump at a shared
epoch, supply [one-sided states in memory](trajectory.md#time-and-support)
and declare the impulse.

Put all shape changes, segment boundaries and state and covariance knots
on a common timeline. One method is to collect the union of all normalized
edges and then pass the additional interior instants through
`trajectory::Request::splits` when producing the final ledgers.
Recompute the shape sweeps for these edges. Preserve the original
preparation and aligned nominal products separately. All replacements
must have the same grid, frame, normalization method, original spacing
policy and object identities. Every secondary source digest must agree
with nominal. A change in secondary orbit determination requires a new
baseline.

Construct the protected `orbital_fleet::Plan` with the aligned nominal
ledger. Declare `rescreen::Requirements` from the independent duty list.

- `nominal` is the expected ledger identity.
- `secondaries` contains every required catalog ID exactly once.
- `scenarios` lists all expected unique, nonzero scenario IDs, roles,
  parent relationships and aligned ledger identities. A candidate has no
  parent. A dispersion or actual reconstruction names its candidate
  directly. Require the reconstruction explicitly when applicable.

Supply one `rescreen::Replacement` per duty. Keep all input spans and
ledgers alive and immutable until the call returns. The caller remains
responsible for the applicability and physical validity of the
independently propagated source models.

```cpp
using namespace conjkit;
auto report = rescreen::bounded(plan, requirements, replacements, initial_run, 16);
if (!report) return false;
auto status = rescreen::current(*report, initial_run, latest_run, now);
return report->complete() && status && *status == manifest::Change::current;
```

The optional last argument to `bounded` is the number of complete pair
timelines per local worker. A positive width runs
[bounded workers](orbital_shards.md) and performs exhaustive coordinator
verification for the nominal and all alternatives. Zero selects direct
indexed traversal. A failed dispatch or rejected packet produces an
execution error. A successfully reconciled screen with unknown geometry
remains in the returned campaign. Use `shards::matches` with
`report->manifest` to compare an external worker retry with
`report->nominal` or a specific `scenario.study`.

## Inspect the results

Each scenario is screened against the entire secondary inventory.
Scenarios are ordered by ID independently of request or completion order.
`changes` uses the nominal comparison. `against_candidate` adds a direct
comparison to the parent candidate for dispersions and actual
reconstructions. A hash binds the canonical run, ordered relationships,
full geometry, work outcomes and visit associations. Different
partition widths do not change this identity.

A pair-slab count establishes inventory coverage. Visit comparisons
operate on exact dyadic time brackets. Each `VisitRef` retains the
snapshot, ordered pair, original visit and half-open range of cells.
Contiguous visits split at physical breaks. Opposite sides of an impulse
remain separate even when both are inside on the edge. Matching checks
ordered roles, the same secondary source, intersecting time brackets
and the impulse limits that actually touch each piece. Local source
segment numbers have no identity across products.

Outer brackets identify possible pairings. A one-to-one match also
requires intersecting intervals of guaranteed contact. Any unresolved
cells outside this interior must have reached the requested tolerance.
For a fixed sphere they must prove strictly decreasing range on approach
or strictly increasing range on departure. An unresolved interior band,
a work limit, or a shape whose membership cannot be inferred from range
retains the ambiguity. Even a fully confirmed visit does not by itself
establish a unique minimum or any probability claim.

The compact study archive stores guaranteed contact as `inside_lo_ns`
and `inside_hi_ns`, rounded **inward** to integer TAI nanoseconds. Missing
integer support or an incident impulse prevents an overlapping match in
this summary. Use the full orbital re-screen for exact dyadic and
one-sided comparisons. Older v1 archives with neither field on any
visit can be read under their original outer-bracket convention. Re-run
those cases to obtain confirmed common support.

| Change | Meaning |
| --- | --- |
| `repeated` | Unique confirmed counterparts with equal retained brackets |
| `shifted` | Unique confirmed counterparts with overlapping, different brackets |
| `introduced` | Confirmed replacement visit whose support was outside in the nominal comparison |
| `removed` | Confirmed earlier visit whose support is outside in the replacement comparison |
| `ambiguous` | Multiple possible counterparts, incompatible sides or unconfirmed contact |
| `uncovered` | Counterpart trajectory or volume coverage is missing or invalid |

`VisitDelta::topology` records a split, a merge or a many-to-many overlap
when more than one association is possible. The ambiguous disposition
remains in force. Each affected piece has its own reference. A gap in
the counterpart's timeline withholds any whole-pair removal claim, even
if the gap is outside the original visit. Campaign digest version 2
includes topology. Recreate older campaigns before reuse.

A bracket can change even when the physical TCA stays the same.
Check each `study` and its pair records alongside the deltas. If neither
screen produces a candidate on an unavailable span, only the study
records the missing coverage.

`complete()` checks classified coverage, localization of uncertain
contact cells, unique associations and unchanged campaign contents.
A campaign with a new hit can still be geometrically complete. Review
each risk against independently qualified evidence for the exact
release predicate. Check `current`
against the actual prior and latest manifests at review time. Expiration,
incomplete dependency coverage, changed relevant artifacts and stale or
malformed records all prevent reuse. Neither predicate authorizes a
command.

## Tests

```sh
cmake -S . -B build/replacements -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/replacements --target test_orbital_rescreen test_rescreen
ctest --test-dir build/replacements --output-on-failure -R '^conjkit\.(orbital_rescreen|rescreen)$'
```

The fixtures include a circular encounter, two visits in a single slab,
a maneuver edge with two independent limits, ambiguous overlap, a missing
nominal bound, a new contact with a different secondary, product reissue,
late revisions, a reconstructed trajectory, a worker retry and a work
limit with an already-confirmed endpoint. Equivalent queries vary
translations, epoch, knot density, scenario order and partition width.
