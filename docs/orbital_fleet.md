<!--
@file orbital_fleet.md
@brief Prepare and audit continuous fleet screening over normalized, bounded source products.
@author Watson
-->

# Bounded orbital fleet screening

`orbital_fleet::scan` checks bounded trajectories against moving volumes.
It retains every pair's history, including exclusions, visits and gaps.
For sparse output, use [tiles](#stream-sparse-catalogs).

Link `conjkit::geometry` and include `<conjkit/orbital_fleet.hpp>`.

## Prepare one immutable query

1. Call [`trajectory::normalize`](trajectory.md) with versions, pinned time conversion, TAI interval,
   common inertial frame and maximum original spacing. Use `Request::splits`
   for shape changes or comparison grids. Supply trajectories that
   already include any maneuvers. File inputs require strictly increasing
   epochs across segments. In-memory C++ products can supply [one-sided
   states](trajectory.md) at declared boundaries. Preserve gaps.
2. Give each object a deterministic norm bound and nonzero bound identity.
   Cover every original interval before restriction, including frame,
   observation, interpolation and physical errors. Zero assumes an exact
   model. Missing bounds leave the pair interval missing.
3. Supply a `schedule::Sweep` per ledger slab and a nonzero profile digest.
   Include frame, orientation and dimension errors. Leave unavailable
   sweeps empty. All pairs share the sweep. Use an enclosing sweep for
   rejection only, then query actual pair-specific shapes separately.
4. Set tolerances (seconds), depth and node limits. A protected ID makes
   that object primary. Otherwise scan all unordered pairs in source order.
   Keep ledger and volumes immutable during the call.

Compare both traversals for a fixed 1 km sphere with digest `profile_hash`.

```cpp
#include <conjkit/orbital_fleet.hpp>
#include <utility>

auto compare(const conjkit::trajectory::Ledger& ledger, conjkit::digest::Hash profile_hash) {
    using namespace conjkit;
    const screen::Sphere sphere{1000.};
    std::vector<std::optional<schedule::Sweep>> volumes(
        ledger.edges().size() - 1, schedule::Sweep{sphere, sphere});
    const orbital_fleet::Plan plan{ledger, volumes, profile_hash, {1e-4, 40, 8191}};
    return std::pair{orbital_fleet::scan(plan, orbital_fleet::Mode::exhaustive),
                     orbital_fleet::scan(plan)};
}
```

Check both `std::expected` results for structural errors. Allocation and vector length
exceptions can propagate. Use nontrapping binary64, round to nearest,
gradual underflow and no implicit contraction or reassociation.

## Read the evidence

`Study::snapshot` binds ledger hash, normalized controls, bounds, geometry
support, profile digest, dimensions, orientation error, roles, method
version and work limits across traversals. Keep ledger and profile for
replay. Each `Pair` owns source digests, a `schedule::Study` and one
`Record` per original slab with source segments, support and bound status.

Check the pair-slab counts against both sums.

```text
total = tested + pruned = outside + hits + unresolved + missing + faults
```

A hit proves at least one point on or inside the volume, possibly an
endpoint. Visits can cross slabs and a slab can hold multiple visits.
Inspect `detail.visits`, `detail.boundaries`, `detail.cells` and
`detail.limited` for candidate intervals, one-sided limits, unresolved geometry
and work that stopped at a limit.
`classified()` requires definite slab contact decisions and a confirmed
point in every candidate visit. Timing and contact multiplicity can
remain uncertain. `detail.retain_at_tca()` tests closest-approach
candidates. Use visits to check for entry between extrema, which can
occur in an elongated volume. Classification grants no clearance.

Relative controls subtract primary from secondary. The largest 1-norm
of the exact three-coordinate subtraction residuals enlarges the summed
position bound. Six times that residual enlarges the normalized derivative
bound when available. Normalization already includes restriction and
construction errors. [Schedule coverage](schedule.md) explains outward
margins. Missing or unusable data cannot certify separation.

Indexing saves subdivision work. Both traversals store all pair-slab
dispositions and surviving cells. For fixed shapes and precomputed
absolute cubics, see [the fleet index](fleet_index.md).

## Diagnose closest approach

Call `orbital_fleet::diagnose_minimum` with the original pair and ledger.
Pass a visit index for a local bracket. `orbital_fleet::minimum` returns
only successful brackets. Neither establishes probability applicability.
With a gap elsewhere in the request, a local bracket requires contiguous
coverage through the visit and proved separation immediately before
and after it. A global minimum still requires full coverage.

A stationary band needs strict curvature and compatible joins. Strict
trends can prove an endpoint minimum or, with opposite signs, a cusp
at a continuous impulse. Even zero range at a shared knot needs evidence
against competing minima on both sides. Check for missing support,
unsupported jumps, exhausted work, tangency, plateaus or competing
extrema within a single connected visit.

## Stream sparse catalogs

Link `conjkit::screening` and include `<conjkit/tiles.hpp>` for sources with independent state and
covariance knots. Supply TAI reporting edges and one sweep per bin.
Clear `splits` and `expected_identity` before `tiles::prepare`.
Keep borrowed products, impulses and boundaries unchanged through every
job and replay.

~~~cpp
using namespace conjkit;
tiles::Plan plan{sources, offsets, request, edges, volumes, profile_hash,
                 {1e-4, 40, 8191}, 16};
plan.max_pair_tiles = 5000;
auto jobs = tiles::prepare(plan);
if (jobs) {
    auto result = jobs->scan();
    // Check result, coverage and every unresolved candidate before use.
}
~~~

* **Preparation.** Index validated stencils in TAI. Size
  `request.max_intervals` for every source and refined pair grid per job.
  Split varying size or attitude sweeps at interior source knots. Fixed
  profiles permit staggered epochs. `Inventory::overlay` accepts newer
  revisions for unchanged object IDs and shares unaffected indices.
  A refused call returns a `tiles::Failure`: the `tiles::Error` of the
  plan, the `trajectory::Issue` that names a rejected source, or the
  `schedule::Error` of the scheduler, such as an unsupported
  floating-point environment.
* **Exclusion.** Reproduce each object's absolute Bernstein hull from
  frozen sources, including pre-clipping model error and rounding. Both
  hulls must be bounded over the tile. On at least one axis the upper
  limit plus profile support, rounded up, must lie strictly below the
  other lower limit. Gaps prevent whole-tile rejection of incident pairs.
* **Survivors.** Refine each pair on its own knot union. `tested` counts
  submitted reporting bins. Gaps and faults persist even with a known
  hit. A boundary hit may belong to two closed bins. Joined visits retain
  one owner and both physical limits.
* **Execution.** Local `scan` stores one active job, source indices and
  output. Dense catalogs may need narrower tiles or more capacity.
  For distributed runs, call `run` for ordinals 0 through `size() - 1`.
  `join` checks packets and replays distinct jobs in time order. Exact
  retries cost no extra replay. Missing, conflicting or stale packets,
  interrupted joins and capacity failures return errors.

### Reconcile geometry and risk separately

A geometric miss can still have a nonzero expected entry count.
Covariance support establishes only that brackets exist. Use the original
roster, sparse rows and hull certificates to recover every required pair.
Compute [entries](ephemeris_pc.md) over the requested interval from both
source products. Preserve gaps and numerical failures. Reporting edges do
not define encounters. Assess initial occupancy and overlap probability
separately.

In [`conjkit.tiles.exact`](../tests/tiles.cpp), A and E miss the 1 m sphere by
99 m. With 5,001 m² of relative position variance per axis, the reported
calculation gave about 2.81 × 10⁻⁶ expected entries in six seconds.
The test checks the result against an independent flux lower bound
(about 2.43 × 10⁻⁶). C's state gap and D's missing covariance leave some
pairs unassessed. The test compares exhaustive, indexed and tiled scans
for ten pairs, or four when D is protected.

### Measured synthetic workload

The [benchmark](../tests/tiles.cpp) uses 4,000 objects on the same
circular path in the XY plane with different Z offsets. One object
crosses the first object's path at 0.5 m/s halfway through the interval.
The screening sphere has radius 50 m. This synthetic workload measures
sparse geometry screening. It cannot predict operational latency or
establish probability accuracy.

`test_tiles --orbital 2160 4000 0 0` takes the bin count, object count,
stagger flag and protected flag. Set either flag to 0 or 1. Staggering
shifts each object's sample times earlier by its zero-based index modulo
120, in seconds.

The recorded runs used one worker on a shared 32 GiB Apple M4, Apple
Clang 17 Release, strict binary64 and contraction off. For 2,160 bins,
the estimated storage was 968,576,000 bytes for sources and axes,
34,560,000 for hull output and 7,810,560,000 for dense arcs alone.
The table gives peak resident memory (`wait4`), elapsed times and
nearest-rank median and p95 latency per 16-bin tile. Throughput divides
all pair-bins, including compressed exclusions, by scan time alone.

| Epochs and roles | Bins | Pair-bins | Peak RSS bytes | Prepare s | Scan s | Median / p95 ms | Pair-bins/s | Output bytes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Aligned, all | 64 | 511,872,000 | 39,043,072 | 0.47 | 0.31 | 63 / 120 | 1.65e9 | 1,025,464 |
| Aligned, all | 512 | 4,094,976,000 | 315,146,240 | 3.79 | 2.33 | 72 / 112 | 1.76e9 | 8,195,704 |
| Aligned, all | 2160 | 17,275,680,000 | 1,017,544,704 | 17.18 | 13.43 | 94 / 168 | 1.29e9 | 34,571,432 |
| Aligned, protected | 2160 | 8,637,840 | 1,015,939,072 | 17.16 | 14.13 | 103 / 155 | 6.11e5 | 34,571,432 |
| Staggered, all | 2160 | 17,275,680,000 | 991,444,992 | 17.12 | 18.43 | 120 / 263 | 9.37e8 | 34,571,480 |
| Staggered, protected | 2160 | 8,637,840 | 977,682,432 | 25.27 | 24.21 | 174 / 280 | 3.57e5 | 34,571,480 |

Each 72-hour case used 120 s bins, 135 jobs, and 7,998,000 pairs or
3,999 protected pairs. Only 16 pair-bins needed explicit analysis. Two
hit bins formed one confirmed visit. No missing, faulted or unresolved
bins or retries occurred. Output includes hulls and excludes allocator
overhead and vector slack. Each run prints input and result digests.

| 72-hour case | Ordered input SHA-256 |
|---|---|
| Aligned, all | ce9c758a27f016bd04d19eb42de482ba604b95fb5b88c6d64f71677746246ce5 |
| Aligned, protected | ec466535bb9bba602f6d552502e334f5fce0093eeca2e01b61197ebf25a04832 |
| Staggered, all | 438f2dbe93005e42b5855c006e9c882587a3dd4288d9dca7bdb0384940fdc830 |
| Staggered, protected | 88ce96b6a286742d4edcf0fa8a3d4ec13b9c8376777107db7d07e88583ee86e8 |

`conjkit.tiles.exact` also checks separating axes, brackets and ownership
across tile widths. `conjkit.tiles.shards` exercises six jobs, retries,
reordering, interruption, capacity errors, conflicting duties and stale
revisions.

## Verification

The [circular control](../tests/orbital_fleet.cpp) uses
\(r=7\,278\,000\) m, \(\mu=3.986004418\times10^{14}\) m³/s² and opposite
rates of magnitude \(n=\sqrt{\mu/r^3}\). Exact range
\(2r|\sin(n(t-119.9))|\) crosses 1 km at 119.9 ± 0.06756272264080703 s.
The relative fourth derivative is bounded by \(2rn^4<1.7\times10^{-5}\)
m/s⁴. Position, velocity and control budgets of 10⁻⁵ m, 10⁻⁸ m/s and
10⁻⁵ m give a 9.18002030 m Hermite allowance before restriction at
120 s spacing. A 3 km out-of-plane offset proves a miss.

```sh
cmake --preset release
cmake --build --preset release --target test_orbital_fleet test_schedule test_index
ctest --preset release -R '^conjkit\.(orbital_fleet|schedule|index)$'
```
