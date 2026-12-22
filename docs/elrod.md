<!--
@file elrod.md
@brief Integrate paired miss-aligned chords under the selected covariance policy.
@author Watson
-->

# Elrod circular encounter probability

Elrod estimates the Gaussian probability inside the collision disk by
integrating chords parallel to the projected miss vector. Link
`conjkit::probability` and supply the same projected Gaussian and combined
radius as for [the principal-axis rules](pc.md). All lengths are in meters.
[Encounter preparation](geometry.md#encounter-projection) projects the miss
onto the plane perpendicular to relative velocity. Reversing the normal
or either in-plane axis leaves the disk probability unchanged.

```cpp
#include <conjkit/elrod.hpp>

const conjkit::pc::Plane plane{{3., 4.}, 9., 2., 5.};
const auto result = conjkit::pc::elrod(plane, {1.}, {.order = 63});
```

Check the returned `std::expected` before reading `probability`.
The example gives about 0.0143617920381623. The default policy leaves
positive-definite planes unchanged. For a nonpositive eigenvalue,
[CARA's Elrod helper](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Utils/RemediateCovariance2x2.m#L142-L206)
tries standard deviation floors of 0.0001, 0.0003, 0.001, 0.003, 0.01
and 0.03 times the combined radius, in order. Conjkit checks the scaled
determinant with compensated products and uses the first positive-definite
result. The variance floor in m² is the square of the selected standard
deviation. Inspect `result->audit` for the before and after variances.
See [covariance policy](pc.md#fixed-order-and-covariance-policy) for
strict mode and explicit floors.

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

## Sources

The reference implementation is [PcElrod](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcElrod.m) in the pinned CARA
release, which cites the dissertation below.

- Elrod, C., "Computational Bayesian Methods Applied to Complex Problems in
  Bio and Astro Statistics," doctoral dissertation, Department of Statistical
  Science, Baylor University, 2019
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Elrod_2019_Dissertation.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
