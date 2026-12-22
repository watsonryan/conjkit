<!--
@file pc.md
@brief Projected collision probability.
@author Watson
-->

# Projected collision probability

Use [`disk`](../probability/include/conjkit/pc.hpp) for a circular collision region
and `principal_square` for a circumscribed square aligned with the covariance
eigenvectors. Both integrate a bivariate Gaussian in an orthonormal encounter
plane. Choose the epoch and projection, account for correlations, and check
that a short, linear encounter with Gaussian uncertainty describes the case.

```cpp
#include <conjkit/pc.hpp>

const conjkit::pc::Plane plane{{137, 0}, 900, 0, 961};
const auto circle = conjkit::pc::disk(plane, {30});
const auto square = conjkit::pc::principal_square(plane, {30});
```

The mean is in meters. The three entries of the symmetric covariance are
`xx_m2`, `xy_m2` and `yy_m2` in square meters. Both functions take the combined
positive hard-body radius in meters as a `conjkit::HardBodyRadius`. Brace the
value, as above, or write `HardBodyRadius{30}`. A bare number does not convert,
so a radius cannot be swapped with a variance floor or a tolerance. Check the
returned `std::expected` before reading `probability`. A failure supplies an
error code and leaves the probability unknown. Store successful values as
point estimates.

## Interpreting the region

Both regions center on zero separation. The square has side length twice
the radius. Since it contains the disk, its exact Gaussian mass is at least
as large. The numerical estimates carry no certified bounds.

For the synthetic covariance and 30 m radius above, the disk estimate
falls below 10⁻⁴ at 137 m and below 10⁻⁷ at 182 m. The square estimate
exceeds the corresponding threshold in each case.

| Mean position (m) | Disk | Principal square |
| --- | ---: | ---: |
| (137, 0) | 7.338327554739 × 10⁻⁵ | 1.205372439539 × 10⁻⁴ |
| (182, 0) | 7.367474520360 × 10⁻⁸ | 1.349793032573 × 10⁻⁷ |

The [portable report](../validation/README.md#portable-numerical-report)
compares the exact regions separately from the integration errors. For
the 128 synthetic inputs on macOS ARM64, the principal circumscribed
square added 25.84% to 42.25% relative to the disk and changed 5 of
512 threshold decisions. The principal equal-area square differed by
−0.18% to +1.33% and changed none of those decisions. These ranges
describe the sampled inputs only.

## Numerical method and limits

The implementation scales the covariance by a power of two, obtains the
smaller eigenvalue from the determinant divided by the larger eigenvalue, and
rotates the mean into the principal basis. The two coordinates then have
independent normal distributions. A product of interval probabilities gives
the square mass. For narrow intervals a sixth-order density expansion avoids
cancellation between nearly identical normal CDF values.

When the eigenvalue gap exceeds half the major eigenvalue and the covariance
has a nonzero cross term, the implementation rotates the mean with the
longer column of the covariance minus the minor eigenvalue times the identity.
It accumulates the products with explicit fused residuals before applying
the normalization. This protects a small minor coordinate obtained by
subtracting much larger terms. Nearly equal eigenvalues use the scaled
unit-vector calculation to avoid normalizing a vanishing column.

Write the absolute means as \((m_x,m_y)\), and their standard deviations as
\(s_x \ge s_y\). For the disk, the standardized minor-axis coordinate
\(t=(m_y-y)/s_y\) ranges over \([(m_y-R)/s_y,(m_y+R)/s_y]\). Each chord has
half-width \(w=\sqrt{R^2-(m_y-s_y t)^2}\). The kernel integrates

\[
\phi(t)\left[\Phi((m_x+w)/s_x)-\Phi((m_x-w)/s_x)\right]
\]

over that interval clipped to ±39 standard deviations. The implementation
factors the chord width using the distances to the two untrimmed endpoints.
A sine-squared substitution regularizes the endpoints. Composite eight-point
Gauss–Legendre panels double through 1,024 panels, for at most 16,376 total
nodes. A centered isotropic disk uses the closed-form Rayleigh CDF.

- Adaptive disk quadrature requires two successive relative changes of at
  most 2 × 10⁻¹³. It returns an error otherwise. The absolute final change is
  `refinement_delta`. Agreement of successive estimates cannot certify accuracy.
- Integration requires positive principal variances with a minor-to-major ratio
  above 10⁻¹⁰ after any method-specific clipping.
- An offset mean with relative eigenvalue separation at or below the square
  root of binary64 machine epsilon gives `ambiguous_axes` for the square.
  A centered mean permits the orientation-independent isotropic square.
- For a centered isotropic disk the exact complement is
  \(\exp(-R^2/(2\sigma^2))\). When its closed-form mass rounds to one
  at exponent 37 or larger, the true probability lies between the
  predecessor of one and one. The estimate reports one and sets
  `rounded_one`. The centered solution also retains `log_complement`
  before rounding. This remains a model calculation, with nonzero miss
  probability in exact arithmetic.
- A computed zero or subnormal mass gives `underflow`. A saturated
  quadrature result gives `saturation`. Combined radii above 10,000
  minor-axis standard deviations, fully remote tails and arithmetic
  overflow remain explicit range failures.
- The kernel assumes strict binary64 arithmetic with gradual underflow.
  Qualification of hardware, math libraries and execution time remains open.

## Fixed order and covariance policy

`principal_circle` takes a `pc::PrincipalMode`. Use
`PrincipalMode::circumscribed_square()`, `PrincipalMode::equal_area_square()`,
`PrincipalMode::adaptive()` for adaptive disk integration, or
`PrincipalMode::fixed(n)` for a second-kind Gauss–Chebyshev rule of 2 to
65,536 nodes. The default is `fixed(64)`. CARA writes the same choice as
one integer: −1, 0, 1 or the order. `PrincipalMode::from_cara` and
`cara()` convert, and a YAML case keeps that integer in `mode`.

The [fixed rule](../probability/planar/pc.cpp) skips its quadrature when the major-axis
width test sets `clip_bound`. Otherwise it compares orders \(n\) and
\(\lfloor n/2\rfloor\). Acceptance requires \(n\ge4R/s_y\), a normal
binary64 probability strictly between zero and one, and a change no greater
than 2 × 10⁻¹³ times the finer estimate. If any check fails, the result
records a fallback to adaptive disk integration with the ±39 sigma tail
limit. Set `adaptive_fallback` to false to return `no_convergence` instead.

`principal_circle` follows the [CARA PcCircle rule](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcCircle.m#L430-L457).
At least one principal variance must be positive. The default policy raises
any variance below `(1e-4 * radius_m)²` to that value in m². This changes the
probability distribution. Inspect `result->covariance.audit` for the
original and adjusted variances in descending order, the threshold,
input positive definiteness and whether either variance changed.

Set `covariance_policy = pc::CovariancePolicy::strict` to disable clipping
in this method, [Elrod](elrod.md) or [Foster](foster.md). Under the default
`cara` policy a positive `minimum_variance_m2` overrides the method's floor.
Combining an explicit floor with strict mode is invalid. The lower-level
`disk`, `principal_square` and one-argument `condition` use the supplied
moments unchanged. For separate projected object ellipses use
`uncertainty::project` with the two marginal objects.

## Conjunction diagnostics

Link `conjkit::probability` and include
[diagnostics.hpp](../probability/include/conjkit/diagnostics.hpp) to evaluate the
circle and the underlying geometry in a single call. This example assumes
independent errors, a minimum speed of 0.01 m/s and a maximum absolute
time correction of 60 s.

```cpp
#include <conjkit/diagnostics.hpp>

auto analyze(const conjkit::encounter::Object& primary,
             const conjkit::encounter::Object& secondary, double radius_m) {
    return conjkit::diagnostics::circle(
        primary, secondary, conjkit::encounter::Independent{}, {.01, 60.}, radius_m);
}
```

Check the result before reading `principal.estimate.probability`,
`principal.estimate.sigma_m` or `rtn_sigma_m`. The `clock_deg` and
`miss_sigma_m` fields are optional.
Both [encounter objects](geometry.md#encounter-projection) must refer
to the same epoch. The primary defines a stable radial, transverse and
normal frame. The RTN standard deviations and spectral condition numbers
describe the input position covariances, including the two cross terms
for a dependent pair. The combined and projected condition numbers use
the ratio of the largest eigenvalue to the smallest before any variance
floor. As in [PcCircleWithConjData](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcCircleWithConjData.m#L233-L295),
a deterministic direction has zero original standard deviation and a
singular covariance has infinite condition number. Only the integrated
plane receives the floor. Invalid marginal covariances fail before projection.

The principal standard deviations, clock angle and miss-direction
uncertainty describe the effective ellipse after the selected floor.
The clock angle is measured from the primary-minus-secondary projected
miss toward the relative angular momentum axis, modulo 180 degrees.
It is absent for an unresolved principal orientation or zero miss.
The distance to the one-sigma ellipse along the miss direction is
`miss_sigma_m`. It is absent at zero miss. The velocity separation angle
`phase_deg` is absent for a stationary secondary. Both angles use degrees.

## Independent checks

[Tests](../tests/pc.cpp) cover analytic limits, correlated covariances, rotations
and rescaling, a thin ellipse near tangency, and a narrow-axis tail.
The correlated and displaced disk reference values were calculated with
90-digit decimal arithmetic by expanding the Cartesian density on a unit disk.
For the density at \((Ru,Rv)\), factor out its value at the origin and expand
the remaining exponential in powers of \(u,v\). Odd moments vanish. The average
of \(u^{2p}v^{2q}\) over the unit disk is

\[
\frac{(2p)!(2q)!}{4^{p+q}p!q!(p+q+1)!}.
\]

Multiplying the averaged expansion by the origin density and \(\pi R^2\)
gives the disk mass. Truncation at total degrees 120 and 180 gave the same
first 36 significant digits for the four moment fixtures and the two offsets
in the table. This cross-check uses a different method from the chord
quadrature. It does not replace the separate 53-case comparison.

The [Decimal audit](../validation/README.md#separating-projection-from-integration)
uses the same moment identity with two truncations and two working precisions.
Its [results](verification.md#high-precision-diagnostics) distinguish
integration accuracy on a supplied plane from sensitivity to projecting
three-dimensional states and covariances into that plane.

## Sources

`principal_circle` follows [PcCircle](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcCircle.m) in the pinned CARA
release, which cites the method below. The adaptive `disk` integral is native
to this library.

- Alfano, S., "A Numerical Implementation of Spherical Object Collision
  Probability," The Journal of the Astronautical Sciences, Vol. 53, No. 1,
  pp. 103-109, 2005
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Alfano_2005_Numerical_Implementation_of_Spherical_Object_Collision_Probability.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
