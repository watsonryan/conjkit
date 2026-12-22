<!--
@file fleet_index.md
@brief Fleet sweep-and-prune assumptions, accounting and local measurements.
@author Watson
-->

# Fleet index

`index::scan(plan)` skips linear pair-slabs whose padded spatial bounds
prove separation. It can save time on sparse catalogs. When every pair
overlaps, sorting and retaining the results can make it slower than
[exhaustive traversal](#verification-and-benchmark).

Link `conjkit::screening` and include `<conjkit/index.hpp>`. Supply the same
immutable `fleet::Plan` as for `fleet::scan`. Leave `protected_id` empty
for all unordered pairs or set it to the primary key. Use a common
inertial frame, time origin, slab boundaries and fixed screening axes.
Each slab uses its own left-endpoint state through its closed right
endpoint. The next slab starts independently.

The result owns every hit, unresolved row, gap and fault, including the
original IDs, slab index, pass and error. All-pairs orientation follows
input order. A protected ID always comes first. Output follows slab
order and deterministic spatial traversal within each slab. Join to
exhaustive output by (primary, secondary, slab). The index omits
individual outside rows.

- `total = pruned + tested = outside + candidates.size()`
- `candidates.size() = hits + unresolved + missing + faults`
- `outside` includes every strict spatial exclusion and every tested miss.

Counts describe unique pair-slabs. A one-row fleet validation probe supplies
the checked inventory size and structural errors before traversal. This extra
call contributes no row to the counts. A temporary ID-sorted view avoids the
quadratic duplicate check on unordered input. Validation leaves original
track orientation intact. Allocation and vector length exceptions propagate.
The index stores all candidates or fails. Use paged `fleet::scan` when
the retained inventory may exceed available memory.

## Bounded cubic trajectories

For normalized products with independently versioned source support,
moving volumes, inspectable separation margins and whole-pair visits,
use [bounded orbital fleet screening](orbital_fleet.md).

Use `index::bounded(plan, options)` for curves with justified interpolation
bounds. A preliminary linear scan could discard a pair whose curves
enter the volume between endpoints.

The bounded API takes an `index::BoundedPlan` with strictly increasing TAI instants,
a fixed sphere, box or ellipsoid, and one `index::BoundedTrack` per object.
Supply one optional `index::Cubic` per closed interval. Its four Bernstein
controls are **absolute** inertial positions in meters. Use
`schedule::hermite_error` for each object's cubic Hermite model when its
smoothness, endpoint errors and fourth derivative bounds are justified.
Include all numerical control construction error. Use an absent arc
where a defensible trajectory or bound is unavailable. Put discontinuities
on grid edges. Supply the motion on each side of an impulse and flag the
outgoing arc. The flag records a boundary and leaves the controls unchanged.

Provide at least two distinct nonzero object IDs. If a protected ID is
selected, it must appear in the catalog. Keep all input spans alive and
unchanged throughout screening. The fixed dimensions must be positive
and finite in the common inertial axes. Use a stable nontrapping binary64
environment with rounding to nearest, gradual underflow, no reassociation
and no implicit contraction. The bounded API rejects unsupported rounding
or subnormal handling before pruning.

Each position error bounds the Euclidean norm of the deviation throughout
the interval. A derivative bound covers the derivative with respect to
normalized time, so multiply a velocity bound in m/s by an upper duration
in seconds. Both bounds use meters and must be nonnegative and finite.
Zero denotes an exact quantity. Controls at uncertain epochs must account
for the effect of timing uncertainty. Each retained schedule applies the
given positive tolerance in seconds, a depth from zero through
`screen::max_refinement_depth`, and a positive node budget. Reaching a
limit can leave cells unresolved. No excluded row is evidence about
motion outside its supplied bounds.

This exact cubic enters the unit sphere twice although both endpoints
are outside. The example links only `conjkit::screening`.

```cpp
#include <conjkit/index.hpp>

int main() {
    using namespace conjkit;
    const std::array<Instant, 2> edges{{{0}, {1'000'000'000}}};
    index::Cubic origin{};
    origin.error = {0., 0.};
    auto crossing = origin;
    crossing.control_m[0][0] = crossing.control_m[3][0] = 4.;
    crossing.control_m[1][0] = crossing.control_m[2][0] = -4.;
    const std::array<std::optional<index::Cubic>, 1> a{origin}, b{crossing};
    const std::array tracks{index::BoundedTrack{1, a}, index::BoundedTrack{2, b}};
    const auto result = index::bounded({edges, tracks, screen::Sphere{1.}, 1},
                                       {1e-4, 20, 4095});
    return result && result->coverage.hits == 1 &&
                   result->candidates.front().detail.visits.size() == 2
               ? 0
               : 1;
}
```

For an installed package, use the exported target for both APIs. It
brings in the fleet, schedule, refinement and screening libraries.

```cmake
find_package(conjkit CONFIG REQUIRED)
add_executable(check_bounded example.cpp)
target_link_libraries(check_bounded PRIVATE conjkit::index)
```

For each coordinate, the minimum and maximum over the four controls
enclose the entire cubic by the Bernstein convex hull property. Expand
the interval outward by the supplied position error plus half the shape
support along that axis. Since both objects receive this padding, strict
disjointness on one axis proves separation for every point in the slab.
Missing, invalid and unbounded hulls always proceed to refinement.

Every surviving pair on each closed interval goes to [schedule::scan](schedule.md).
The relative cubic uses secondary minus primary controls. The bound on
its position error adds the two trajectory errors and the largest sum
of absolute subtraction residuals over the four controls. These residuals
are recovered with FastTwoSum and accumulated upward. Three times each
adjacent control difference forms a derivative control, so six times the
maximum subtraction error bounds that contribution to the normalized
derivative. A missing derivative bound on an uncertain position stays
unknown and can leave the times of closest approach unresolved.

Each `BoundedRecord` retains the original slab index and a separate
`schedule::Study` with local slab number zero. A confirmed visit establishes
a hit even when its exact duration remains uncertain. Inspect the cells
for unresolved portions and the partition status for missing or invalid
motion. Visits meeting at a grid boundary remain separate one-sided
records. A single visit count across slabs requires reconciliation.
The linear and bounded APIs use the same coverage-count identities.

The orbital regression in [tests/index.cpp](../tests/index.cpp) uses two
counter-rotating circular trajectories at 7,278 km radius. They cross
at 119.9 s on a 120 s grid. The tangent lines miss a 1 km sphere on
both slabs. The bounded cubic test confirms the first-slab visit using
a combined Hermite position error of about 9.18 m.

## Linear traversal

Build padded Cartesian intervals for each trajectory from its starting
position and fused endpoint. For each slab choose the axis with the largest
overall span divided by sum of widths. Sort by lower endpoint and break ties
by input offset. For each interval walk forward until the next lower bound
strictly exceeds its upper bound. Test overlap in the remaining coordinates.
Touching intervals survive. A single-primary query takes one linear pass over
the bounds without sorting. Every surviving pair goes through a two-track,
one-slab call to `fleet::scan`, preserving the kernel's rounding and errors.

Tracks with gaps or unsafe arithmetic bypass the sweep. Pair each such track
with all safe tracks and with earlier bypassed tracks exactly once. In
primary mode any unsafe member forces the pair through the fleet kernel.
This preserves the kernel's priority for gaps over invalid motion.

With n tracks, k overlaps along the chosen axis and f bypassed tracks,
all-pairs work per slab is O(n log n + k + fn). A protected-primary slab is
O(n). Unordered ID validation adds O(n log n) once. Storage is O(n + retained
rows). Long sweeps, dense catalogs and many gaps can require quadratic work.

## Why linear separation permits pruning

The argument depends on the current `screen::linear` implementation. Recheck
the bounds if its arithmetic or fault conditions change. Use strict binary64,
round to nearest, gradual underflow, no reassociation or implicit contraction,
and a stable nontrapping environment. The index disables pruning on a failed
rounding or subnormal probe. It only prunes inside these inclusive limits.

| Quantity | Allowed range |
| --- | --- |
| Position component magnitude | 0 to 2^40 m |
| Velocity component magnitude | zero or 2^-40 through 2^20 m/s |
| Duration h | positive through 2^20 s |
| Each screening half-width a | 2^-20 through 2^40 m |

For one coordinate define S = 1 + |x| + |v|h in SI numerical values. The
computed pad per track is a + 2^-40 S. Both tracks get a full half-width.
The extra width trades some pruning for a wide margin around contact.
For a pair let B = S1 + S2 + 2a. Under these limits every absolute endpoint,
relative component evaluated on the slab, and padded endpoint has scale at
most B before rounding. With u = 2^-53, even allowing 64uB for endpoint,
subtraction, padding and kernel coordinate rounding is conservative. The two
state differences contribute at most u times the sums of absolute inputs
(with velocity scaled by h). The endpoint FMA and padded endpoints each
add at most a few uB. Each outward adjacent-number step costs at most
2u times the operand scale plus one subnormal quantum. The unit term in S
covers underflow. The spare a + 2^-40(S1 + S2) exceeds 64uB.

Thus strict disjointness separates the entire rounded relative trajectory
from one face with margin. For a box, the outward face sum and quotient
cannot move the crossing back into the slab. Multiplying the quotient error
by absolute speed brings it back to position units, within the same margin.
For a sphere or ellipsoid, the separated coordinate alone has normalized
magnitude near two or greater even at the closest point. The outward metric
lower bound exceeds one throughout the clipped time interval. The kernel
returns outside before computing unconstrained crossing windows.

Arithmetic faults also matter. Distinct allowed binary64 velocities differ
by at least 2^-92 m/s. A nonzero normalized speed component is at least
2^-132 before outward rounding. Its square remains normal with ample room.
Relative positions and speeds are bounded by 2^41 and 2^21 respectively.
After normalization these bounds become 2^61 and 2^41. Projection magnitudes
stay below 2^105, positive squared speeds exceed 2^-265, and center times
stay below 2^371 seconds in magnitude. Box face quotients stay below 2^136
seconds. Clipped coordinates and squared metrics remain finite. Zero
relative velocity takes the kernel's plateau path. Outside this envelope
even a distant pair can fault, so the index delegates it to the kernel.

## Verification and benchmark

Run from the repository root with Apple Clang 17 or a comparable C++23 compiler.

```sh
c++ -std=c++23 -O3 -fno-fast-math -ffp-contract=off -Icore/include -Iscreening/include screening/indexing/index.cpp screening/fleet/fleet.cpp screening/refinement/schedule.cpp screening/refinement/refine.cpp screening/refinement/screen.cpp tests/index.cpp -o /tmp/conjkit-index-local
/tmp/conjkit-index-local --benchmark
```

[Differential tests](../tests/index.cpp) compare counts and every retained
field against exhaustive traversal across three shapes, shuffled IDs,
all primary positions, multiple slabs, dense overlap, gaps, faults,
unsupported rounding, near tangency, cancellation and randomized exponent
ranges. Both traversals share the linear kernel. Agreement tests the index
but cannot establish the accuracy of that kernel independently.

The recorded medians cover five invocations on arm64 with Apple Clang 17.
Times include validation and index construction. Exhaustive traversal uses
4,096-row pages with a preallocated buffer. The index allocates its retained
vector.

| One-second slab | Pair-slabs | Pruned | Retained | Index ms | Exhaustive ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1,200 tracks, sparse all-pairs | 719,400 | 718,800 | 600 | 0.103 | 51.421 |
| 12,000 tracks, sparse primary | 11,999 | 11,998 | 1 | 0.106 | 0.889 |
| 300 tracks, dense all-pairs | 44,850 | 0 | 44,850 | 5.818 | 3.650 |

Synthetic tracks start in coincident pairs spaced 100 m apart along X or all
at the origin for the dense case. Y speeds cycle from 0 to 0.5 m/s in
0.125 m/s increments. The sphere radius is 1 m. Spacing along X lets the
index discard all but 600 of 719,400 pairs in the sparse case. In the dense
case the index discarded none. Its median time was 5.818 ms versus 3.650 ms
for exhaustive traversal. Measure representative catalogs before choosing
a traversal.
