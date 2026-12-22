<!--
@file credibility.md
@brief Ground study of Gaussian credibility in two and three dimensions.
@author Watson
-->

# Collision credibility

Collision credibility \(U_c=\exp(-d^2_{\min}/2)\) measures how close
the most likely admissible configuration is to the Gaussian mean in
Mahalanobis distance. For example, a mean inside the disk gives
\(U_c=1\) even when most of the Gaussian mass lies outside. Use
[`pc::disk`](pc.md) for the integrated collision probability in the plane.

Link the host target `conjkit::credibility` and include
[credibility.hpp](../probability/include/conjkit/credibility.hpp).

```cpp
#include <conjkit/credibility.hpp>
#include <array>

namespace c = conjkit::credibility;
constexpr conjkit::Covariance3 unit{{{1,0,0}, {0,1,0}, {0,0,1}}};
constexpr conjkit::rates::Gaussian state{{{3,0,0}, {-2,0,0}}, unit, {}, unit};
const auto plane = c::disk({{3,4}, 4,0,4}, {1.});
const auto epoch = c::sphere(state, {1.});
constexpr std::array offsets{0., .5, 1.};
const auto series = c::maximum(conjkit::rates::Arc{state}, offsets, {1.});
```

Check each `std::expected`. The disk and single-epoch sphere examples
both have minimum squared distance 4 and score \(\exp(-2)\). The two
arguments use meters and square meters for position geometry. The sphere
also requires velocity in meters per second and corresponding SI covariance
units. All state components refer to one inertial basis and epoch.

## Closed disk

Let \(m\) be the projected position mean, \(A\) its positive definite
covariance and \(R>0\) the combined radius. The objective is
\((x-m)^T A^{-1}(x-m)\) on \(\|x\|\le R\). A mean inside or on the
disk gives score one. Otherwise the optimizer satisfies

\[
    x(\lambda)=(I+\lambda A)^{-1}m,\qquad
    \|x(\lambda)\|=R,\quad \lambda>0.
\]

The norm decreases monotonically. The minor eigenvalue supplies a bracket
for bisection. The implementation rescales the covariance by a power of two
and uses the reciprocal multiplier for large shifts. Near tangency the
solver compares changes in squared radius using
\(\|m\|^2-\|x\|^2=\lambda x^T A(m+x)\). This retains small displacements
that can disappear when subtracting rounded norms. The returned diagnostic
includes the nearest disk point and its relative radius residual.

The minor-to-major variance ratio must exceed \(10^{-10}\). The default
iteration budget is 128, with at most 256 permitted. A residual of
\(10^{-10}\) or larger gives `no_convergence`.

## Sphere and velocity conditioning

Write the supplied relative state as \((r,v)\), with position covariance
\(A\), velocity-position cross block \(B\) and velocity covariance \(C\).
For outward unit normal \(n\) define

\[
\begin{aligned}
z &= Rn-r, & p(n) &= z^T A^{-1} z,\\
\mu(n) &= n^T(v+B A^{-1}z),&
s^2(n)&=n^T(C-B A^{-1} B^T)n.
\end{aligned}
\]

The effective objective on the sphere is

\[
    p(n) + \frac{\max(0,\mu(n))^2}{s^2(n)} .
\]

The [rate model](rates.md) provides the conditional velocity covariance.
The search accepts a positive definite residual or an exactly deterministic
velocity. In the deterministic case only directions with \(\mu(n)\le0\)
are admissible, including tangency by convention. A wholly outward field
can leave no admissible direction. A partially singular residual is
unsupported. The result includes the optimizing normal, position term,
outward velocity penalty and the numerical search residual.

### Numerical search

The search starts with the eight octants of the sphere. Each triangle
lies in a spherical cap centered on the normalized sum of its vertices.
The largest chord distance from the center to a vertex gives the cap width.
For each \(\tau\ge0\) the quadratic

\[
   J_\tau(n)=p(n)+2\tau\mu(n)-\tau^2s^2(n)
\]

is a lower estimate of the effective objective in exact arithmetic.
The implementation tests zero, the maximizing multiplier at the cap center
when defined, and an additional multiplier chosen from tangent gradients.

For a quadratic \(J\) at cap center \(u\), let \(g\) be its gradient and
\(H\) its half Hessian. A displacement \(d\) to another unit vector
satisfies \(u^T d=-\|d\|^2/2\). For cap width \(w\) this gives the estimate

\[
J(u+d)\ge J(u)-w\|g-u(u^Tg)\|+
  w^2\min(0,\lambda_{\rm low}(H)-u^Tg/2).
\]

The implementation uses a Gershgorin lower estimate for the least
eigenvalue, a floating-point allowance and a bounded local tangent search.
The triangle with the smallest lower estimate splits into four children
until the best feasible objective and remaining estimates differ by at
most `tolerance` in squared distance. These binary64 calculations do
not certify a global bound. The default tolerance is \(10^{-8}\) and
the default budget is 65,536 triangle evaluations per epoch. Permitted
budgets range from 8 to 1,000,000. Budget exhaustion, failed conditioning
and score underflow return explicit errors.

## Time and validity

`maximum` accepts either ordered `Sample` records or a [ballistic arc](rates.md)
and an explicit array of time offsets. Both return the supplied times, all
individual results, the first occurrence of the largest score, and the
total triangle count. The default time budget is 4,096 samples. An
invalid or failed sample rejects the entire series. Time offsets must
be finite and strictly increasing. A sampled maximum
can miss an intervening peak. Study the sensitivity to grid spacing,
window choice, covariance model and numerical controls.

These independent diagnostics use the objectives described in the
[pinned credibility methods](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/CredibilityOfCollision).
The caller chooses the dimensional model and provides the orbit and
covariance. These credibility calculations neither fit an orbit nor repair covariance.
The comparisons below test the specified objectives. They do not qualify
the methods for flight or establish operational decision criteria.

[Tests](../tests/credibility.cpp) construct oblique disk optima from the
multiplier equation and check the one-ULP tangency regime. A receding
isotropic sphere example has objective \(10-6x+4\max(0,x)^2\) for the
first normal component \(x\). Its minimum at \(x=3/4\) gives 7.75.
Other checks cover velocity correlation, deterministic motion, orientation
changes, failure budgets and ties on the time grid.

## Refining a nonlinear time history

`peak` takes a function producing the relative Gaussian at a requested
time and an initial grid with both endpoints. It preserves the grid
series and refines each sampled local maximum, including boundary
candidates, by golden-section search. The objective is the effective
squared distance. This avoids losing the ordering of scores close to
one. `PeakOptions::time_tolerance_s` controls the temporal bracket
width and `spatial.max_samples` covers both the initial and refined
evaluations. Every state must pass the conditional covariance checks.
A provider error or exhausted budget fails the entire result.

For a Hall orbital encounter, link `conjkit::hall` alongside
`conjkit::credibility` and supply the same marginals and cross block
used for the rate calculation.

```cpp
#include <conjkit/credibility.hpp>
#include <conjkit/hall.hpp>

namespace c = conjkit::credibility;
std::expected<c::Peak, c::Error> orbital_peak(const conjkit::hall::Encounter& pair,
                                             std::span<const double> offsets) {
    c::Path path = [&](double t) -> std::expected<conjkit::rates::Gaussian, c::Error> {
        auto local = conjkit::hall::overlap(pair, t);
        if (!local) return std::unexpected(c::Error::state_failure);
        return local->state;
    };
    return c::peak(path, offsets, {pair.radius_m});
}
```

Use a sufficiently fine initial grid to separate distinct peaks. Unresolved
maxima can lie between probes. The continuous test uses a radial mean
\(3+(t-3/8)^2\) meters, its derivative as the radial velocity and unit
covariances. At the off-grid time 3/8 s the minimum distance to a unit
sphere is two and the velocity penalty vanishes, giving \(U_c=e^{-2}\).

## Direct reference checks

The [optional comparison](../validation/credibility_reference.py) supplies
constructed plane distributions and precomputed overlap data with known
optima to the native and pinned credibility functions. This isolates the
optimization from the orbit and covariance propagation. It exercises
64 planes and 64 spatial samples. The largest native relative errors
against the analytic optima were 4.45 × 10⁻¹⁵ and 1.34 × 10⁻¹⁵.

Relative to the original functions run in Octave, the largest native
differences were 5.33 × 10⁻¹⁵ in 2D and 1.05 × 10⁻⁵ in 3D. The source uses
a coarser angular search in 3D. Independently optimizing that same
source objective with tighter angular resolution reduced the largest
3D difference to 6.67 × 10⁻¹⁶. The comparison uses 10⁻¹² for the
plane, 10⁻¹⁰ for the analytic and refined spatial checks, and 10⁻⁴
for the default spatial search.

## Sources

The reference implementations are [Uc2D_Credibility](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/CredibilityOfCollision/Uc2D_Credibility.m) and
[Uc3D_Credibility](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/CredibilityOfCollision/Uc3D_Credibility.m) in the pinned CARA release, which cite the
method as follows.

- Delande, E. D., Jones, B. A., and Jah, M. K., "Exploring an Alternative
  Approach to the Assessment of Collision Risk," Journal of Guidance, Control,
  and Dynamics, Vol. 46, No. 3, pp. 467-482, 2023.

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
