<!--
@file refine.md
@brief Enclose contact and stationary intervals on cubic trajectories.
@author Watson
-->

# Continuous screening of a relative cubic

[`screen::refine`](../screening/include/conjkit/refine.hpp) bounds the intervals
where a relative cubic can enter a volume or reach stationary range.
A retained interval can contain several visits or extrema.

Supply four cubic Bézier control points in meters. The first and last
are endpoint positions. The two interior
controls determine the endpoint derivatives. All points represent secondary
minus primary in the same fixed axes as a sphere, box or ellipsoid centered on
the primary. With duration $T>0$ seconds and normalized time $u=t/T$, the
model is

$$
r(u)=(1-u)^3 P_0+3u(1-u)^2 P_1+3u^2(1-u)P_2+u^3 P_3.
$$

This cubic crosses the center three times, at normalized times
0.25, 0.5 and 0.75.

```cpp
namespace sc = conjkit::screen;
const sc::CubicSegment path{
    {conjkit::Vec3{-9., 0., 0.}, conjkit::Vec3{13., 0., 0.},
     conjkit::Vec3{-13., 0., 0.}, conjkit::Vec3{9., 0., 0.}}, 10.25};
std::array<sc::Cell, 1024> cells{};
auto stats = sc::refine(path, sc::Sphere{0.125}, {.tolerance_s = 1.e-5}, cells);
```

## Reading the partition

On success, examine the first `stats->used` entries. Their exact, increasing
fractional intervals cover the entire segment, with only a shared endpoint
between neighbors. The physical `time_bounds_s` values enclose each interval
after conversion to seconds. Those enclosures may overlap. Apply the membership
and derivative statements only on the exact fractional intervals.

- For volume contact, retain every `inside` and `unresolved` interval. An
  `inside` result proves membership throughout the cell. A group of adjacent
  retained cells may contain multiple visits. Treat a shared endpoint as one
  time in the union of those cells.
- For Euclidean closest approach, consider both segment endpoints, every
  `possible_stationary` interval and every `plateau`. These candidates include
  possible maxima and repeated roots. Counting them can overstate or understate
  the number of minima. An anisotropic volume can be entered away from closest
  approach.
- The `unresolved` count includes either kind of uncertainty. A `tolerance`
  stop means the cell reached the requested width. It does not imply a unique
  root or prove a crossing. Depth, node and capacity stops count separately.
- On a fault, ignore the entire output and preserve the whole segment as
  incomplete. Empty storage gives `no_storage`. With at least one output slot,
  the routine can retain the entire segment as a single cell.

## Bounds and work limits

Each coordinate lies inside its Bernstein control hull. De Casteljau bisection
at the midpoint produces two smaller control polygons with outward bounds.
The derivative with respect to $u$, divided by three, has quadratic Bernstein
coefficients $P_{i+1}-P_i$. The code subdivides those coefficients independently
and bounds their dot product with the position. This gives the sign of the
squared range derivative wherever the bounds exclude zero. It preserves
stationary candidates even when the derivative never changes sign.

For a box, coordinate bounds are compared with the half-widths. For an
ellipsoid the test bounds the sum of squared coordinates normalized by
semi-axis lengths. A sphere uses three identical scales. The tests are
inclusive at the boundary and reject only proved separation. Arithmetic
requires strict IEEE binary64 with round-to-nearest, gradual underflow and
no reassociation or implicit contraction.

The depth-first traversal uses a fixed stack of 49 nodes. It reserves one
evaluation and one output slot for each pending sibling before splitting.
With $N$ evaluations and $L$ output cells, $N=2L-1$. When several limits
apply, stop reasons take precedence in order of requested width, depth,
node budget and storage. The caller controls work and memory through
`RefinementOptions` and the output span. A larger buffer permits tighter
brackets on a subsequent call.

The bounds apply to the polynomial defined by the supplied binary64 controls.
They exclude interpolation error, ephemeris and time uncertainty, rotating
axes and motion between discontinuities. Split the trajectory at changes
of model and preserve gaps explicitly. Use the [segment exclusion
test](screen.md) only where its deterministic motion bounds hold.

[Tests](../tests/refine.cpp) cover the three visits above, a tangency between
outside endpoints, a stationary point with no derivative sign change,
off-TCA entry, a plateau on the volume boundary, each work limit, subnormal
durations and exact rational sample checks for 35 integer cubics in three
volumes.
