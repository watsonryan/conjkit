<!--
@file foster.md
@brief Gaussian collision regions aligned with the projected miss vector.
@author Watson
-->

# Foster encounter-plane study

[`foster`](../probability/include/conjkit/foster.hpp) integrates a bivariate Gaussian
over a disk or a square aligned with the projected miss. Each region
centers on zero separation. Supply an orthonormal plane
with mean in meters and covariance in square meters, plus the combined
hard-body radius in meters. The caller chooses the epoch and projection,
accounts for correlation, and assesses whether a short, linear encounter
with Gaussian uncertainty is a useful model.

```cpp
#include <conjkit/foster.hpp>

namespace pc = conjkit::pc;
const pc::Plane plane{{3., -1.}, 4., .5, 1.};
const auto circle = pc::foster(plane, {1.5});
const auto square = pc::foster(plane, {1.5}, {pc::FosterRegion::square});
const auto equal = pc::foster(plane, {1.5}, {pc::FosterRegion::equal_area_square});
```

Check each returned `std::expected` before reading `probability`. An error
leaves the probability unknown. The three regions give these point estimates
for the synthetic example.

| Region | Half-width \(w\) | Half-height \(h(x)\) at \(x\) | Probability |
| --- | --- | --- | ---: |
| `circle` (default) | \(R\) | \(\sqrt{(R-x)(R+x)}\) | 0.0919108018471693 |
| `square` | \(R\) | \(R\) | 0.1194600119061404 |
| `equal_area_square` | \(R\sqrt{\pi}/2\) | \(w\) | 0.0909633104396719 |

The circumscribed square contains the disk. The equal-area square loses
part of the disk near each axis and gains area at the corners. Its Gaussian
mass can be higher or lower than the disk mass.

## Orientation and conditional integral

For projected mean \(\mu\) and distance \(d=\|\mu\|>0\), the x axis is
\((c,s)=\mu/d\) and the y axis is \((-s,c)\). The rotated mean is
\((d,0)\). This choice of square generally gives a different probability
from [principal_square](pc.md), which uses covariance eigenvectors.

At exactly zero miss the circle uses the supplied plane axes. Both square
modes return `FosterError::undefined_axis` by default, even for isotropic
covariance. To choose the supplied axes explicitly, pass
`{pc::FosterRegion::square, pc::ZeroMiss::plane_axes}` or the corresponding
equal-area option. For any nonzero miss the square follows the miss direction.

Write the rotated covariance as
\(\left(\begin{smallmatrix}a&b\\b&e\end{smallmatrix}\right)\).
The marginal standard deviation is \(\sigma_x=\sqrt a\). At fixed \(x\),
the conditional mean and standard deviation of \(Y\) are
\(m(x)=(b/a)(x-d)\) and \(\sigma_c=\sqrt{(ae-b^2)/a}\).
With standard normal density \(\phi\) and CDF \(\Phi\), the integral is

\[
\int_{-w}^{w}
  \frac{\phi((x-d)/\sigma_x)}{\sigma_x}
  \left[
    \Phi\left(\frac{h(x)-m(x)}{\sigma_c}\right) -
    \Phi\left(\frac{-h(x)-m(x)}{\sigma_c}\right)
  \right]\,dx .
\]

The result includes the chosen x axis, distance, half-width, both standard
deviations and conditional slope \(b/a\). The implementation rescales the
covariance by a power of two and uses the larger diagonal as a pivot to
evaluate the projected variance. It uses complementary tails for remote
chords and four-point Gauss–Legendre integration for very narrow chords
to avoid cancellation in the CDF difference.

## Work and failure conditions

The integrator splits \(x/w\) at the marginal mode, the closest approach
of the conditional mean to the chord interior and any boundary crossings
that fall inside the interval. Each of at most five pieces uses tanh–sinh
quadrature with transformed coordinate from −4 to 4. The initial mesh
has 17 nodes. Halving the step reuses the previous nodes. With `n` mesh
halvings, `evaluations` is bounded by \(5(16\cdot2^n+1)\), at most 40,965.

| Error | Condition |
| --- | --- |
| `invalid_input` | Nonfinite inputs, nonpositive radius, unknown options, `relative_tolerance` outside (0,1), or `max_refinements` outside 1 through 9. |
| `undefined_axis` | A square at zero miss without an explicit orientation. |
| `covariance` | After applying the selected policy, the covariance fails positive definiteness or its minor-to-major eigenvalue ratio is at or below \(10^{-10}\). |
| `numerical_range` | Unsupported scales, overflow, underflow or saturation. |
| `no_convergence` | Budget exhausted before the estimate met the refinement test. |

The default budget allows nine halvings. Acceptance requires at least three
halvings and two successive changes no larger than `relative_tolerance`
times the current estimate. The default tolerance is \(10^{-12}\).
Budgets of one or two cannot yield a successful estimate.
`refinement_delta` records the last absolute change. Mesh agreement supplies
no certified error bound.

The implementation assumes strict binary64 with gradual underflow. It
rejects half-widths above 10,000 minor-axis standard deviations. Marginal
or conditional contributions beyond 39 standard deviations are treated as
zero. A wholly remote marginal interval, a zero or subnormal final mass,
or an accepted mass within 32 machine epsilons of one triggers a range
error. By default, [CARA's Foster rule](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc2D_Foster.m#L95-L103)
raises each projected principal variance below `(1e-4 * radius_m)²` to
that threshold in m². This applies to all three shapes. Inspect
`result->audit` for the original and adjusted variances. The
[strict policy](pc.md#fixed-order-and-covariance-policy) disables clipping.
The result retains the actual moments, original definiteness and repair flag.

The unnormalized integral is \(2\pi\sigma_x\sigma_c P_c\).
`integral_m2` is empty if this area falls outside the normal binary64
range. Multiply a value in m² by 10⁻⁶ to obtain km².

## Checks and scope

[Tests](../tests/foster.cpp) compare circles to a centered Rayleigh CDF
and to [disk](pc.md), which integrates in the principal basis. They check
squares against independent normal products, rotations, scale changes and
correlated reference values. For the correlated square fixtures, expanding
the Gaussian density at \((wu,wv)\) as a Cartesian power series permits
termwise integration on the unit square. Odd powers in either variable
vanish. Each even monomial \(u^i v^j\) contributes \(4/((i+1)(j+1))\)
times its coefficient and the Jacobian \(w^2\). With 85-digit decimal
arithmetic, truncating before total degree 120 or 180 gave the same first
60 significant digits for the four square fixtures.

These checks cover ground studies. They do not establish agreement with
an external implementation, flight qualification or operational suitability.

## Sources

The reference implementation is [Pc2D_Foster](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc2D_Foster.m) in the pinned
CARA release. The pinned sources cite the method as follows.

- Foster, J. L., and Estes, H. S., "A Parametric Analysis of Orbital Debris
  Collision Probability and Maneuver Rate for Space Vehicles," NASA/JSC-25898,
  Aug. 1992.

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
