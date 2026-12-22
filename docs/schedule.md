<!--
@file schedule.md
@brief Bounds and event reconciliation for moving screens on a shared time grid.
@author Watson
-->

# Continuous pair coverage

`schedule::scan(edges, inputs, options)` reports contact intervals,
possible extrema and gaps for one ordered pair. A visit may include
multiple encounters when uncertainty or work limits prevent separation.

Link `conjkit::screening` and include `<conjkit/schedule.hpp>`.
Supply one more TAI grid instant than there are input slabs. Split the grid
at burns, invalid spans, product changes, model changes and discontinuities.
Each slab is closed on both sides and has its own relative motion and shape.
Use an absent model to represent a gap. Mark an impulse on the slab
starting at the burn epoch. Supply the motion on each side yourself.
The flag records a discontinuity and applies no velocity change.

## Model and uncertainty

Time within each slab is the normalized fraction u in [0,1]. The duration
is the exact difference in TAI nanoseconds. Use secondary minus primary
cubic Bernstein controls in a shared inertial frame, in meters. For
endpoint positions p0 and p1, velocities v0 and v1 and duration h seconds,
the Hermite controls are p0, p0 + h v0/3, p1 − h v1/3 and p1.
The relative centerline is the exact polynomial of the supplied binary64
controls. Include numerical construction error in the model bounds.

`Motion::error.position_m` must bound the Euclidean norm of the difference
between the represented trajectory and this centerline throughout the slab.
Explicitly supply zero for an exact cubic. `derivative_m` bounds the error
in the derivative with respect to **u**. Multiply a velocity error bound
in m/s by a conservative duration in seconds to obtain this quantity.
A positive position uncertainty with no derivative bound retains the
entire slab for possible stationarity. The true relative trajectory must be
differentiable inside each slab for the closest-approach sign test.

### Cubic Hermite bounds

`hermite_error(h, M, p, v, c)` computes conservative uniform bounds using
a duration upper bound h, a bound M on the norm of the fourth time
derivative of the true trajectory, position and velocity endpoint error
bounds p and v, and an extra per-control construction error c. It requires
a four-times continuously differentiable relative trajectory. The bounds are

- Position error ≤ M h⁴ / 384 + p + h v / 4 + c.
- Normalized derivative error ≤ M h⁴ / 2 + 3 p + 2 h v + 6 c.

For position, project onto any unit direction and use the scalar Hermite
remainder M t²(h−t)²/24. For the derivative, subtract the third-order
Taylor polynomial about the left endpoint. The remainder and its
normalized derivative have norms at most M h⁴/24 and M h⁴/6. Only the
right endpoint contributes to their Hermite interpolant. The absolute
derivatives of its two basis functions are at most 3/2 and 1. Including
the Taylor remainder derivative gives a factor 19/48, bounded by 1/2.

Endpoint position basis functions are nonnegative and sum to one. The sum
of absolute slope basis functions is u(1−u). The corresponding derivative
sums are bounded by 3 and 2. The Bernstein convex hull bounds construction
error by c. The derivative controls are three times adjacent differences,
so their errors are at most 6 c. All arithmetic for the upper bounds rounds
outward. A covariance sigma or sampled maximum cannot establish M or any
other uniform deterministic bound. Supply justified input bounds or retain
the affected interval as missing.

## Shape and orientation

Supply a sphere, box with half-widths or ellipsoid with semi-axes at both
ends of each slab. Interpolate dimensions linearly between like shapes.
`dimension_error_m` bounds each dimension's departure from this path.
Each endpoint length must strictly exceed this bound.

The scalar-first quaternion rotates inertial coordinates into the local
shape frame with a right-handed active rotation. Interpolate the supplied
quaternion components linearly and normalize at evaluation time.
The endpoint signs choose the path. There is no automatic sign flip.
Components must have magnitude at most one with at least one component of
magnitude 1/4 or greater at each endpoint. To exclude a zero interpolant,
at least one component must keep its sign or become zero at only one end.
Split the path when this condition is too restrictive.

For scalar w, vector v and nominal position r, the rotated vector equals
r + 2 v × (v × r + w r) / (w² + v·v). Interval arithmetic encloses this
expression over the whole cell. If the denominator bound reaches zero,
the coordinate enclosure falls back to the position norm bound. For
rotation error angle at most θ the extra displacement is at most
min(2, θ) times the nominal norm. The implementation uses the larger
one-norm bound and adds the position error once. A sphere needs no frame
correction. Include residual rotation and growth errors when using this
model to enclose another attitude or covariance law.

## Indexed geometric exclusion

`schedule::scan_indexed` first validates each slab exactly as `scan` does.
It bounds every local length by the larger endpoint length plus dimension
uncertainty, rounded outward. The largest such length encloses a sphere
or ellipsoid in every direction. For a box, the Euclidean norm of the
three enlarged half-widths bounds the corner radius. Orthogonal rotation
preserves these bounds, including all allowed orientation errors.

For each signed inertial coordinate, take the minimum of all four signed
Bernstein controls, then subtract the uniform position error. Round down
both this difference and the further subtraction of the shape support
radius. A strictly positive finite margin certifies separation everywhere
on the slab. Each `Partition::exclusion` records the axis, sign, error,
enlarged lower bound, support radius and margin. Overflow or lack of
separation leaves the full refinement path active.

A pruned partition has zero refinement nodes, one outside cell tagged
`Stop::excluded`, and outside evidence at both one-sided boundaries.
Range trend is left possible-stationary. This preserves conservative
TCA-only encounter screening. Use exhaustive `scan` if all range
extrema outside the volume also matter.

## Evidence and boundaries

For each dyadic cell the implementation subdivides both position and its
normalized derivative by de Casteljau's algorithm. The coefficient hulls
bound each coordinate. A box rejects on strict separation from any face.
A sphere or ellipsoid rejects when the lower bound on the sum of squared
normalized components strictly exceeds one. A cell is inside only if all
allowed positions and volumes satisfy the predicate. Otherwise it remains
unresolved. The inertial position and derivative dot product independently
bounds the sign of the range-squared derivative. Zeros, repeated roots and
plateaus survive without a sign-change assumption.

The result uses exact slab and dyadic fraction keys. The authoritative
time is the left TAI edge plus the fraction times the exact elapsed time.
Round outward when exporting brackets to a coarser time scale.

- `slabs` accounts for every requested span, including invalid, missing
  and failed models. An arithmetic fault discards that slab's partial
  partition and makes its whole range unavailable.
- `cells` partitions every analyzed span without holes. Shared endpoints
  are included in both bounding tests. `limited` counts cells stopped
  by a node or depth limit. Every pending sibling receives at least one
  evaluation. Limits apply to each slab separately.
- `boundaries` contains each grid instant once. Both incident endpoint
  tests are retained independently. The earlier retained side owns a
  shared contact, otherwise the later retained side owns it. A missing
  side supplies no conclusion. Even a boundary outside the shape is a
  candidate for minimum range.
- `visits` joins adjacent retained cells within a slab and across a shared
  edge only when both sides there may be in contact. Gaps always break
  visits. A visit is confirmed if any whole cell or incident endpoint
  proves contact. The result preserves cell evidence and impulse flags.
- `stationary` groups possible extrema and plateaus within each slab.
  Retain all groups and all boundary sides for closest-approach work.
  `retain_at_tca()` screens membership over these candidates, including
  all grid endpoints and any unavailable coverage. It can retain maxima
  as well as minima. A moving anisotropic volume can be entered between
  extrema, so any-time screening must still use the visits and gaps.

These intervals bound possible roots without proving uniqueness. Keep
external alerts and risk assessments separate. Geometry alone cannot
establish clearance.

Use strict IEEE binary64 evaluation, round-to-nearest and gradual underflow.
Host allocation exceptions propagate. [Tests](../tests/schedule.cpp) use
analytic cases and independent integer checks for simultaneous rotation,
growth and motion. They also cover work limits, incomplete inputs, shared
impulses and exact tangencies.
