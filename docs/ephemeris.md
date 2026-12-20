<!-- @file ephemeris.md
     @brief Screen a pair of sampled orbit ephemerides and account for gaps.
     @author Watson -->

# Pairwise OEM screening

[`ephemeris::contacts`](../screening/include/conjkit/ephemeris.hpp) bounds contact
and the sign of the range derivative for two Earth-centered orbit
ephemeris messages (OEMs). Decode both with the [product readers](../io/README.md).
Each file must use strictly increasing state epochs, even across segments.
The adapter [refines a relative cubic](refine.md) on each usable interval
and reports gaps separately. After a successful call, check
`coverage->unavailable` and `coverage->unresolved_cells` before drawing
conclusions about the whole timeline.

## Shared domain

Use the [trajectory ledger](trajectory.md) with a verified UTC offset
table when comparing geometry and collision probability, when clipping a
request across offset changes or when preserving [one-sided states supplied
in memory](trajectory.md#time-and-support).
Link `conjkit::ephemeris`. This fragment takes a normalized
`conjkit::trajectory::Ledger` named `ledger` with two tracks in primary,
secondary order. Allocate one record per interval.

```cpp
#include <conjkit/ephemeris.hpp>
#include <array>
#include <vector>

std::vector<conjkit::ephemeris::Interval> intervals(ledger.edges().size() - 1);
std::array<conjkit::screen::Cell, 4096> cells{};
auto coverage = conjkit::ephemeris::contacts(
    ledger, conjkit::screen::Sphere{100.}, {0.001, 40, 4095}, intervals, cells);
```

The returned `identity` equals `ledger.identity()`. Record `i` uses
`arcs[i]` on each track and the ledger edges at indices `i` and `i+1`.
This preserves both source brackets, polynomial decisions and independent
covariance coverage. The adapter subtracts the restricted absolute
controls. A covariance gap alone leaves the geometric interval available.
Both overloads classify the rounded model. Physical separation requires
separate deterministic bounds.

## Per-sample offsets

- Supply distinct object identifiers and one TAI minus UTC offset in whole
  seconds for **each sample** of each product. Flatten the offsets in source
  order across all blocks. Resolve offsets independently using time data
  applicable to each UTC label. A usable boundary at a sample uses that
  sample's offset. An interior boundary uses the common offset of its two
  bracketing samples. An offset change within that pair leaves the boundary
  ambiguous and returns `Error::invalid_epoch`. The adapter checks validity
  and consistency. It cannot determine historical offsets.
- Select either GCRF or EME2000 and a fixed sphere, box or ellipsoid in
  the same axes. A source block in any other frame, including the other
  inertial frame, leaves the affected interval unavailable.
- Set a maximum allowed source sample spacing in nanoseconds. A dense
  secondary product cannot compensate for an excessive primary spacing.
  Set the time tolerance and depth and node limits for each refinement.

This fragment screens a 100 m sphere with a 60 s spacing limit. Supply
decoded `conjkit::io::Oem` objects `a` and `b` in EME2000. Pass
`offsets_a` and `offsets_b` as spans of `const std::chrono::seconds`,
one TAI minus UTC offset per sample.

```cpp
#include <conjkit/ephemeris.hpp>
#include <array>

using namespace std::chrono_literals;
using namespace conjkit;
std::array<ephemeris::Interval, 128> intervals{};
std::array<screen::Cell, 4096> cells{};
const ephemeris::Options options{io::Frame::eme2000, 60s, {0.001, 40, 4095}};
const auto coverage = ephemeris::contacts(
    {a, offsets_a}, {b, offsets_b}, screen::Sphere{100.}, options, intervals, cells);
```

The array sizes and thresholds are illustrative. The
[end-to-end tests](../tests/ephemeris.cpp) include complete synthetic KVN
products with aligned and unequal grids.

## Coverage

The offset-only timeline spans the earliest through the latest sample of **either**
product. It merges the sample epochs and the inclusive `USEABLE_START_TIME`
and `USEABLE_STOP_TIME` boundaries of both products. A missing boundary
defaults to the corresponding segment endpoint. Every adjacent pair of
distinct merged epochs has one record. For example, a block sampled at
0 and 10 seconds with a usable window of [2, 8] seconds yields three records
on an otherwise identical grid. Only [2, 8] is eligible for refinement.
A window of zero duration contributes no refinable interval.

Equal UTC labels must map to the same TAI instant, and TAI must
increase strictly across the merged grid. If the merged grid has only one
epoch, the call returns `Error::no_interval`. If two longer products share
only an endpoint, the call reports the uncovered intervals on either side.

If `contacts` returns an error, ignore both output buffers. For offset-only source
sample counts \(N_1,N_2\) and \(B\) declared usable boundaries across both
products, at most \(N_1+N_2+B-1\) interval slots are needed. Count at most
two such boundaries per segment. Coincident epochs consume only one knot.
A successful call writes exactly `coverage->intervals` records and
`coverage->cells` cells. A completed traversal can include any of these
outcomes.

| Record | Interpretation |
| --- | --- |
| `missing_primary`, `missing_secondary`, `missing_both` | At least one track lacks a bracketing pair in one contiguous block. This includes tails outside the common time span. |
| `outside_usable_window` | At least one source excludes this span from use. |
| `outside_validity` | Caller-supplied limits exclude this interval in the ledger. |
| `unsupported_interpolation` | A declared method or degree is outside the supported profiles below. |
| `spacing_limit`, `unsupported_frame` | The supplied model cannot be applied to a source block. |
| `interpolation_failure` | A relative control coordinate overflowed or became nonfinite. |
| `refinement_failure` | Read `fault` for the kernel error. No cells are usable for this interval. |
| `refined` | Read `refinement->used` cells starting at `first_cell`. Preserve cells with uncertain occupancy or possible stationary range. |

An unavailable interval has no exclusion proof. `coverage->unavailable`
counts these intervals. Cell storage is consumed chronologically. As
capacity runs low, refinement retains coarse cells with explicit stop
reasons. When no slots remain, affected intervals report
`screen::RefineError::no_storage`. `limited_cells` counts cells stopped
by a depth, node or capacity limit. `unresolved_cells` also counts
uncertain cells that reached the requested tolerance.

Adjacent intervals share closed endpoints. Keep knots and both sides
of a discontinuity as possible closest approaches. A cell may contain
several encounters, and one encounter may span multiple cells. Refine
the retained brackets, associate events and account for missing intervals
before counting encounters.

## Interpolation model

Each segment supplies its own position model.

| Declaration | Position and derivative |
| --- | --- |
| Both fields absent with default settings, or `HERMITE` degree 3 | Two-point cubic Hermite using supplied positions and velocities. |
| `LINEAR` with degree 1 or omitted, or `LAGRANGE` degree 1 | A straight chord between adjacent positions. The derivative is the chord slope, even if the reported velocities differ. |
| Other declared methods or degrees, including `HERMITE` or `LAGRANGE` with no degree | The interval remains unavailable. |

A degree without a method, a zero degree or a `LINEAR` degree other than
one invalidates the product. Sample acceleration does not enter either
supported position model.

The offset-only adapter evaluates each original pair at inserted knots from
the nearer endpoint. Each side of a shared linear knot uses its own slope.
An inserted usable boundary leaves the original spacing test and polynomial
unchanged. Both bracketing samples must belong to the same block. No
extrapolation or interpolation across block boundaries takes place.

For duration \(h\) seconds, let \((r_0,v_0)\) and \((r_1,v_1)\) be
the secondary-minus-primary states at the two merged endpoints. The
relative Bernstein controls in meters are

\[
  r_0,\quad r_0 + (h/3)v_0,\quad r_1 - (h/3)v_1,\quad r_1.
\]

Each record preserves the computed binary64 controls and duration.
**The geometric guarantees apply only to the mathematical cubic defined
by those rounded controls.** Input rounding, interpolation errors,
time conversions and the actual spacecraft trajectory require separate
assessment. Changing the source grid can change the rounded model.
Use the TAI endpoints and each cell's normalized fractions to identify
its domain. The relative `time_bounds_s` values refer to the rounded
binary64 duration.

The offset-only merge takes linear work in the input sample count.
Each interval uses at most the requested number of refinement nodes.
The adapter uses caller-owned spans and performs no dynamic allocation.
