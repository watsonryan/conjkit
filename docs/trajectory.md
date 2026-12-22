<!-- @file trajectory.md
     @brief Freeze native and OEM samples on a shared TAI grid with bounded interpolation.
     @author Watson -->

# Shared trajectory domain

[`trajectory::normalize`](../trajectory/include/conjkit/trajectory.hpp) puts
native SI samples on a common TAI grid. The [OEM adapter](#oem-and-mixed-inputs)
adds support for Orbit Ephemeris Messages (OEMs) and mixed catalogs.
Reuse the ledger for [geometry](ephemeris.md) and [entry rates](ephemeris_pc.md)
to preserve the same original sample brackets.

## Native trajectories

Link `conjkit::trajectory` to supply propagated SI states directly.
Its only dependencies are core types and the digest library.
[State samples](../trajectory/include/conjkit/trajectory/states.hpp)
and [covariance transitions](../trajectory/include/conjkit/trajectory/covariance.hpp)
are also available separately.
The example covers two seconds from the TAI epoch with cubic Hermite
interpolation. Covariance is absent.

```cpp
#include <conjkit/trajectory.hpp>

namespace tr = conjkit::trajectory;
int main() {
    tr::NativeProduct path;
    path.object_id = "A";
    auto& arc = path.segments.emplace_back();
    arc.frame = tr::Frame::gcrf;
    arc.profile = tr::Profile::cubic;
    arc.samples = {{{0}, {{7.e6, 0., 0.}, {0., 7500., 0.}}},
                   {{2'000'000'000}, {{7.e6, 15000., 0.}, {0., 7500., 0.}}}};
    const std::array sources{tr::NativeSource{path, 101, 3}};
    const tr::Request window{{0}, {2'000'000'000}, arc.frame, std::chrono::seconds{2}};
    auto ledger = tr::normalize(sources, window);
    return ledger ? 0 : 1;
}
```

Use nanoseconds since 1970-01-01 00:00:00 TAI, meters and m/s. Supply
`NativeSegment::covariances` on its own ordered grid. Keep each epoch
inside the segment and declare the frame of each matrix. Use `Covariance3`
for position in m² or `Covariance6` for Cartesian position then velocity
in m², m²/s and m²/s². The ledger identity distinguishes omitted blocks
from explicit zeros.

The `matrix_si` field of native and OEM covariance knots and the samples
in `Arc::covariance` now hold `CartesianCovariance`, a variant of those
two matrix types. Replace direct indexing with `position_block(matrix)`
to read either position marginal. Use `std::get_if<Covariance6>(&matrix)`
when the calculation needs a full state. A null pointer means velocity
uncertainty is unknown.

The [core geometry types](../core/include/conjkit/geometry.hpp) include
`ReferenceFrame`, `CartesianState` and `Covariance6`. A normalized
`Arc::state` now uses `CartesianState`. Read `velocity_mps` on these
samples. The decoded OEM field remains `io::State::velocity_m_s`.
Pass [`MotionBounds`](../core/include/conjkit/motion.hpp) when the source
has uniform error bounds. The screening API still accepts the same type
as `schedule::ErrorBounds`.

- For a [campaign](study.md), call `study::Product::from_native(metadata, path)`
  or `study::Product::from_oem(metadata, message)`. Each product
  owns one source. Check the result before adding it to the catalog.
  A native creation time, if present, must agree with the archive.
  The [transfer example](../examples/trajectory_comparison/trajectory_comparison.cpp)
  constructs `ProductMetadata` and compares complete source revisions.
  A product keeps the record its factory checked. Read it with
  `product.metadata()` or one field as `product->revision`. To change
  it, call `product.rebind(edited)`, which runs the same checks and
  returns a new product.
  Preparation checks metadata again against the common cutoff.
  A factory or `study::prepare` that rejects its input returns a
  `study::PreparationIssue` as the error. It gives the reason, the field
  and, when available, the object ID and TAI epoch. Compare it with a
  `study::Error` to test the reason alone, and print the reason with
  `study::error_name(issue.reason)`.
- For [time tiles](orbital_fleet.md#stream-sparse-catalogs), set
  `tiles::Plan::native`. Native tracks follow OEM tracks in the roster.
  Use `inventory.overlay({}, replacements)` for a native revision.
  Keep the products and boundary data alive and unchanged through replay.

## OEM and mixed inputs

Link `conjkit::io` and include
[`<conjkit/io/trajectory.hpp>`](../io/include/conjkit/io/trajectory.hpp).
The adapter converts UTC labels to TAI and records whether the decoded
product agrees with its archived bytes. The OEM overload of
`trajectory::normalize` and `normalize_mixed` keep their calling conventions.

For a mixed catalog, put `Source` and `NativeSource` records in an array
of `trajectory::Input` and call `normalize_mixed(inputs, table, request)`.
Only OEMs need the UTC offset table. To prepare two OEMs directly,
choose a positive-duration TAI window, a common GCRF or EME2000 frame
and the longest acceptable original sample interval.

```cpp
#include <conjkit/io/trajectory.hpp>

std::expected<conjkit::trajectory::Ledger, conjkit::trajectory::Issue>
prepare_pair(const conjkit::io::Oem& primary, const conjkit::io::Oem& secondary,
             conjkit::io::OffsetTable table, conjkit::Instant start,
             conjkit::Instant stop) {
    using namespace std::chrono_literals;
    namespace tr = conjkit::trajectory;
    const std::array sources{tr::Source{primary, 101, 3}, tr::Source{secondary, 405, 2}};
    const tr::Request request{start, stop, conjkit::io::Frame::gcrf, 60s};
    return tr::normalize(sources, table, request);
}
```

The archive IDs, product revisions and spacing limit in this example are
illustrative. Both archive and provider IDs must be distinct, with archive
IDs and revisions positive. Both source types borrow their products and
boundary lists for normalization. A successful `Ledger` owns its contents.
Its read-only views expire when their owner moves or is replaced.
A failed call returns a `trajectory::Issue`: the reason, the archive ID of
the source at fault when one is implicated and, for a rejected join, the
boundary epoch with the size of the break and its allowance. Compare it
with a `trajectory::Error` to test the reason alone.

## Time and support

`io::resolve` converts each OEM state, covariance and usable boundary
using the same finite offset table. Native epochs enter the grid directly.
Invalid UTC labels, uncovered epochs and unordered records fail. The ledger
includes both requested endpoints and all interior state knots, covariance
knots, usable boundaries, caller validity limits and additional
`Request::splits`. Boundary instants are deduplicated. The split list must
lie within the request. Set `max_intervals` to bound the number of resulting
intervals, including gaps. Exceeding it returns `Error::interval_limit`
without a partial ledger.

For interval `i` use `edges()[i]` through `edges()[i+1]`, with the same
index into each `tracks()[j].arcs`. Intervals have disjoint interiors
and independent closed endpoint values. File readers require strictly
increasing state epochs across segments. In-memory C++ products can also
represent explicit one-sided limits. Their blocks must have disjoint
interiors. Adjacent blocks touching at a common epoch require a matching
entry in the ordered TAI `Source::boundaries` list. Use `Source::impulses`
instead for compatibility with products that declare only impulse epochs.
Supply both one-sided states in separate blocks and at least two samples
on each side. A declared burn inside a smooth pair fails normalization.

A gap between blocks, a change to unsupported axes, a provider's unusable
padding or a caller validity cut remains visible in `Arc::status`.

Each supported arc retains its original segment index and each bracket's
first sample index, both zero-based. State and covariance stencils include
their original TAI endpoints and both unmodified SI values. Their spacing
tests are independent. Clipping, inserting splits or aligning another
track cannot repair excessive original spacing. `covariance_status` reports
availability, frame, finiteness and symmetry independently of geometry.
A probability calculation additionally needs a valid covariance transport
model across that bracket. A transition between one-sided limits requires
6×6 matrices on both sides to check state covariance continuity. A geometric
hit can remain meaningful with no covariance at all.

The default for an undeclared state model is cubic Hermite. A request can
select linear interpolation for those blocks. A declared model always
takes precedence. The [profile table](ephemeris.md#interpolation-model)
lists supported method and degree combinations. For a position chord,
the derivative is the secant. Physical endpoint velocities remain in
`state.samples` unchanged.

## Physical joins and covariance

Declare each event as a smooth join, a known-time impulse, the edge of a
supplied finite-burn arc, an estimate reset or a gap. A reset starts a new
conditional distribution. A gap has no transition support. A finite burn
requires an already propagated arc with physically continuous edges.
A random impulse epoch remains unsupported. A commanded velocity change,
when supplied, is the **right minus left** velocity in the declared frame
in meters per second. The source's deterministic position error includes
representation error on each side. No orbit uncertainty is added to it.

Use the same nonzero `before` and `after` conditioning key across each
impulse. A continuous intervening block must carry that history to the
next join. Zero means unspecified. Matching numeric covariances alone
can establish compatibility for diagnostic counts. Full covariance
verification requires a declared conditioning history and a jump model.
`delta_checked` records the separate kinematic check.

To check an impulse, provide the state Jacobian J, execution mapping G,
execution covariance Q and the full cross covariance C of state and
execution error. Supply a zero C explicitly when justified. The joint
matrix with diagonal blocks P⁻ and Q and upper off-diagonal block C, as
well as each one-sided covariance, must be positive semidefinite. Checks
use outward Schur elimination with an exact signed-minor fallback for
uncertain pivots, including singular inputs. The ledger compares the supplied
post-impulse covariance with [J G] Cov(state, error) [J G]ᵀ. It leaves the
supplied states and covariances unchanged. The position rows of J must
be the original position coordinates and those of G must vanish.

`Boundary::allowance` contains combined absolute allowances for declared
source precision and transformation error. Derive them in the common
frame and include each error once. `Transition` retains each allowance
and the largest absolute component residual rounded outward in the same
units. The inclusive limits are independent for position (m²), cross
covariance (m²/s) and velocity (m²/s²). An exact declaration uses zero
for all three. An unsupported change, conditioning mismatch or invalid
joint covariance blocks a whole-window count. The individual one-sided
segments remain available for inspection.

## Controls and numerical bounds

The adapter forms an absolute cubic Bernstein polynomial per original
state pair. A linear chord is degree-elevated to cubic. The original
support length must be at most 2⁵³ nanoseconds to keep integer time
differences exact when converting to binary64. A longer supported pair
reports `Status::arithmetic_range`. The restriction from source fractions
`a` to `b` uses the cubic blossom with arguments `aaa`, `baa`, `bba` and
`bbb`. Each ordinate follows the same de Casteljau operations as its
rounding enclosure. Integer ratios and products include one adjacent
binary64 spacing. Sums use an error-free residual, and accumulated
nonnegative errors round outward. Round-to-nearest and gradual underflow
are required. A nonfinite bound makes the arc unavailable.

Let `c` be the largest sum of absolute coordinate error bounds for any
control. This also bounds its Euclidean error. By convexity, the position
error over the whole interval is at most `c` from control construction
alone. The three derivative controls are three times consecutive control
differences, adding at most `6c` to the derivative error. If a caller
supplies uniform position and normalized derivative bounds `p` and `d`
for every original pair, the ledger provides outward bounds on `p+c` and
`d*(b-a)+6c`. The latter is in meters per unit of normalized time on the
restricted interval. A missing derivative bound stays absent.

A supplied bound needs a nonzero `bounds_provenance` digest describing
its basis. Include source measurement, input rounding, model and frame
uncertainties in the caller's contract. Declare zero only when the decoded
binary64 data and adopted interpolant define the exact study model.
Without a contract, `control_roundoff_m` describes numerical construction
alone and `error` remains absent. Pairwise subtraction and volume modeling
require further error accounting for physical exclusion.

## Identity and storage

Each track's provenance digest covers SI data, archive keys, producer,
maneuver and validity declarations, bounds and normalization policy.
OEM identities include raw bytes, decoder version and the offset table.
Native identities include TAI epochs and omit UTC conversion data.
Equivalent OEM and native paths retain distinct provenance.
`Ledger::identity()` binds those ordered sources, the resolved grid
and work limit. To detect stale reuse, rebuild from
the latest inputs with the prior digest in `Request::expected_identity`.
A changed product revision alone returns `Error::stale`. A saved ledger
cannot detect later archive changes on its own.

Normalization allocates storage for original time axes, the merged grid
and one arc per object per interval. The geometry adapter accepts checked
output spans and does no further allocation. The [normalization tests](../tests/trajectory.cpp)
exercise unequal grids, a positive leap second, source gaps, impulse limits,
rounding bounds and changed revisions.
