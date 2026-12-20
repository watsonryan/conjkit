<!--
@file elrod.md
@brief Integrate paired miss-aligned chords with optional covariance repair.
@author Watson
-->

# Elrod circular encounter probability

Elrod estimates the Gaussian probability inside the collision disk by
integrating chords parallel to the projected miss vector. Link
`conjkit::elrod` and supply the same projected Gaussian and combined
radius as for [the principal-axis rules](pc.md). All lengths are in meters.
[Encounter preparation](geometry.md#encounter-projection) projects the miss
onto the plane perpendicular to relative velocity. Reversing the normal
or either in-plane axis leaves the disk probability unchanged.

```cpp
#include <conjkit/elrod.hpp>

const conjkit::pc::Plane plane{{3., 4.}, 9., 2., 5.};
const auto result = conjkit::pc::elrod(plane, 1., {.order = 63});
```

Check the returned `std::expected` before reading `probability`.
The example gives about 0.0143617920381623. The default policy rejects
a nonpositive radius or covariance eigenvalue. To impose a particular variance
floor, pass `minimum_variance_m2`. For example, a floor of one ten-thousandth
of a radius on the standard deviation corresponds to
`(1e-4 * radius_m) * (1e-4 * radius_m)`. The result retains the original
positive-definiteness flag, a separate repair flag and the actual conditioned
moments. A repair changes the physical distribution.

## Conditional integral

Rotate the first axis along the mean miss. A centered case retains the input
axes. For the rotated covariance C, form an upper triangular U satisfying
C = U Uᵀ. The returned entries are U11, U12 and U22 in meters. Compute U11
from the invariant determinant and transverse variance to reduce cancellation.

At a transverse displacement of U22 times z, the conditional mean along
the miss direction is the nominal miss plus U12 times z. Integrate its
normal mass along the available chord and multiply by the marginal density.
Use both signs of z at each positive second-kind Gauss–Chebyshev node.
Short chords use a series to avoid subtracting nearly equal Gaussian CDFs.

The initial order defaults to 64. Odd requests round up to an even order.
At order \(n\), the [integrator](../probability/planar/elrod.cpp) requires
\(n \ge 4\max(R/U_{11},R/U_{22})\) and a change from the coarser estimate
of at most 2 × 10⁻¹³ times the current estimate. The result includes
the requested and final orders, total chord count and final absolute
change. The maximum order is 65,536. A failed refinement,
underflow or saturation produces a typed error. Success gives a numerical
estimate without a rigorous error bound.

The [unit tests](../tests/elrod.cpp) include a correlated plane, a tail near
10⁻²⁶, an exact centered solution, rotated inputs, a singular covariance and
work exhaustion. The [larger comparison](coverage.md) uses independent
Cartesian moments.
