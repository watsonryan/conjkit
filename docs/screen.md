<!--
@file screen.md
@brief Bound separation on a curved segment or test a constant-velocity pass.
@author Watson
-->

# Geometric screening

Use `screen::exclude` to prove separation under deterministic motion bounds.
Use `screen::linear` to test a constant-velocity pass through a fixed volume.
A chord can miss contact along a curved path.

Link `conjkit::screening` and include [screen.hpp](../screening/include/conjkit/screen.hpp).
Express secondary minus primary in one Cartesian frame at a common epoch.
Use meters, seconds, box **half-widths** and ellipsoid **semi-axes**.
Volumes and time intervals include their boundaries.

## Two distinct motion models

For each continuous segment, give `exclude` an upper bound on elapsed time,
an error bound on each relative endpoint and a bound on relative acceleration
throughout the segment. Include conversion, frame, interpolation and
rounding errors in the endpoint bound. Sampling and covariance alone
cannot certify a deterministic bound. Split segments at data gaps,
maneuvers and changes of model.

For elapsed time at most $h$, endpoint norm error at most $e$ and acceleration
norm bounded by $A$, each component differs from the supplied endpoint chord
by at most $e + A h^2 / 8$. Endpoint errors combine by convex weighting and
the second derivative remainder is at most $A t(h-t)/2$ over the interval.
The kernel expands the three coordinate ranges by that padding and bounds the
squared distance to the expanded box from below. A sphere enclosing the requested
volume allows arbitrary rotations. Its radius is the largest semi-axis of an
ellipsoid or the norm of the vector of box half-widths.

Only a successful certificate with `excluded == true` proves separation from the
declared volume. Equality and faults require retention. Keep any independent
reporting or risk decisions separate.

This `linear` example tests a fixed ellipsoid centered on the primary.

```cpp
const conjkit::CartesianState relative{{2., 0., 0.}, {-1., 4., 0.}};
const conjkit::screen::Ellipsoid region{{1., 10., 1.}};
auto pass = conjkit::screen::linear(relative, 2., region);
```

The example has Euclidean closest approach at $2/17$ seconds. The closest
approach lies outside the ellipsoid, yet the trajectory enters at
$(50-5\sqrt{13})/29$ seconds and remains inside until the end of the interval.

## Interpreting a linear pass

The scalar `tca_s` and `miss_m` are estimates. `closest_window` encloses
all Euclidean minimizers. A stationary displacement produces a plateau
covering the whole interval and uses its start as the representative TCA.

For a sphere or ellipsoid the normalized squared distance is
$q(t)=\sum_i ((r_i+t v_i)/a_i)^2$. With $d=\sum_i(v_i/a_i)^2>0$, the
unconstrained minimum occurs at $t_0=-\sum_i(r_i v_i/a_i^2)/d$. The code
evaluates the minimum over the closed interval by clipping $t_0$, then encloses
the two crossings using $q(t)=q(t_0)+d(t-t_0)^2$. For a box it intersects
the three intervals between pairs of opposite faces.

| Result | Action for this volume |
| --- | --- |
| `Contact::outside` | No contact in the interval. The optional window is empty. |
| `Contact::intersects` | Retain the encounter. The window encloses the times of contact. |
| `Contact::unresolved` | Retain the potential encounter and its time bounds for refinement. |
| Fault | Preserve the whole interval as incomplete. |

Windows are outer bounds. Their endpoints can precede entry and follow exit.
The implementation uses bounded work and outward binary64 arithmetic under
round-to-nearest with gradual underflow. It checks the active rounding mode
and subnormal behavior and requires strict compilation without reassociation
or implicit contraction. Fused operations are explicit. The bounds concern
the supplied binary64 motion model. They do not include uncertainty in that
model or justify applying a fixed-axis test to a rotating volume.

## Verification

[Screening tests](../tests/screen.cpp) check every ordered pair of endpoints
on a five-by-five-by-five integer grid against independent integer predicates
for three shapes. In the recorded run, the broad phase excluded 5,510 of
15,625 sphere segments and retained all 4,571 true contacts. Across 46,875
linear tests, the classifier marked every miss and no true contact as
outside. It left 2,762 contacts unresolved. Other cases exercise off-TCA
entry, tangencies, endpoint uncertainty, acceleration, invalid inputs,
floating-point mode changes and overflow. These are synthetic trajectory tests.
