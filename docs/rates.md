<!--
@file rates.md
@brief Gaussian inward crossing rates, time integration and count interpretation.
@author Watson
-->

# Gaussian encounter rates

Integrating the inward flux through the hard-body sphere gives the
expected number of entries. Each inward crossing counts, so one trajectory
can contribute several entries. A pair already overlapping at the start
of a finite window contributes no entry until it exits and reenters.
To estimate the probability of any overlap, account for initial occupancy
and its dependence on later entries.

Link the host target `conjkit::probability` and include [rates.hpp](../probability/include/conjkit/rates.hpp).

```cpp
#include <conjkit/rates.hpp>

namespace r = conjkit::rates;
constexpr conjkit::Covariance3 unit{{{1,0,0}, {0,1,0}, {0,0,1}}};
constexpr r::Arc arc{{{{0,0,0}, {1,0,0}}, unit}};
const auto rate = r::instantaneous(arc.epoch, {1.});
const auto all_time = r::hall_2d(arc, {1.}, {}, r::Probability::single_entry);
const auto window = r::integrate(arc, {-.5,.5}, {1.}, {.max_step_s=.25});
```

Check each returned `std::expected`. In this example the relative mean
travels one meter per second through the origin. The epoch rate is about
0.12098536 entries per second. Straight paths with constant random offsets
enter at most once. The all-time result has `nc` and `pc` about 0.39346934.
The one-second window gives `nc` about 0.11848682 and leaves `pc` absent.

## What the count means

- `Evidence::nc` is the integrated expected number of entries. Repeated
  passages can give more than one. `pc_upper` evaluates the model inequality
  \(P(N\ge1)\le\min(1,E[N])\) on the estimated count.
- `count_only` leaves `pc` absent. Choose `single_entry` only with an
  independent reason to exclude a second entry. A count above one
  contradicts that assumption and leaves `pc` absent.
- `poisson` computes \(1-\exp(-N_c)\) under an explicit Poisson assumption.
  A trajectory retracing itself can be highly dependent between passages.
  Its expected count alone does not justify this assumption.

The inequality holds for the true expected count. Applying it to a
numerical estimate gives no certified bound on the probability.

## Instantaneous flux

Supply secondary minus primary mean position and velocity in a shared
inertial basis at a common epoch. Use SI throughout. For a joint Gaussian
let \(A\) be the position covariance, \(B\) the velocity-position covariance
with velocity rows, and \(C\) the velocity covariance. At position
\(x=R n\) on the sphere, the velocity has conditional mean
\(v+B A^{-1}(x-r)\) and conditional covariance \(S=C-B A^{-1}B^T\).
Here \(n\) points outward. Let \(\mu\) denote the radial component of
that mean and \(s=\sqrt{n^T S n}\). For standard normal density and CDF,
the expected inward speed is

\[
  g(n) = s\phi(\mu/s)-\mu\Phi(-\mu/s)
\]

when \(s>0\), and \(\max(0,-\mu)\) when \(s=0\). The sphere flux is

\[
  \dot N_c(t)=R^2\int_{\mathbb S^2} f_X(Rn,t)\,g(n,t)\,d\Omega .
\]

[`condition`](../probability/orbital/rates_field.cpp) uses triangular solves
and checks the conditional covariance.
`Flow` accepts the residual block directly for an externally defined process.
Position covariance must be symmetric positive definite. Exact zero pivots
with zero remaining column are accepted for the residual block. Positive
Cholesky pivots must exceed \(10^{-12}\) times the largest input diagonal of
their block before taking square roots. The method never clips eigenvalues.

### Orbital ephemeris covariance

`condition_orbital` and `instantaneous_orbital` take a covariance policy.
`Conditioning::strict` uses the checks above. `Conditioning::cara` uses
the [CARA ephemeris rate](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/EphemerisPc/src/EphPc.m)
convention. It raises each relative position eigenvalue below
\((10^{-4}R)^2\) to that value in m². The resulting inverse and determinant
enter the density, conditional mean and residual covariance \(S\).
For \(n^T S n\le0\), the inward speed is \(\max(0,-n^T v)\) using the
nominal relative velocity. This includes exact zero dispersion.
The calculation retains the original \(B\), \(C\) and signed residual.
Negative directional variance indicates an inconsistent or numerically
unresolved conditional distribution.
When the sign varies with direction, the angular rule splits each
meridian at the variance zeros and the nominal velocity sign change.
The standalone [Hall methods](hall.md) distinguish the nominal velocity
in 3D from the conditional velocity used in the 2D time reduction.

The [orbital ephemeris evaluator](ephemeris_pc.md) first checks the supplied
6×6 covariances for positive semidefiniteness. It carries their square roots
through transport and blends the propagated factors by orthogonal rotations.
This preserves singular distributions without adding velocity noise.
During [overlap refinement](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/EphemerisPc/src/PeakOverlapPosEph.m)
the CARA policy applies the same position floor separately to each object's
metric. The rate uses the original relative covariance at the refined point
and applies its own position floor.

`Remediation` records the smallest original position eigenvalue, floor,
number of matrices examined and number of eigenvalues raised. Directional
counts include repeated angular evaluations, with strictly negative values
reported separately. For time integration these counts appear in
`History::quality`. Their values depend on quadrature order.

## Time models

`Arc` uses mean \(r+vt+at^2/2\) with constant deterministic acceleration.
The error motion is ballistic. At time \(t\) in seconds from the supplied
epoch, the covariance blocks are \(A+t(B+B^T)+t^2 C,\ B+t C,\ C\).
`state_at` returns the corresponding conditional field. Alternatively
provide `integrate` with a deterministic `Path` giving a consistent `Flow`
at every requested time. Its moments must describe one differentiable
process. In particular the position covariance derivative must equal
\(B+B^T\). The caller must verify this consistency.

### Analytical time reduction

[`hall_2d`](../probability/orbital/rates.cpp) freezes \(g(n)\) at the epoch
and expands \(-2\log f_X(Rn,t)\) through second order in time. Write \(W\) for the inverse
lower Cholesky factor of \(A\), \(z=W(Rn-r)\), \(w=Wv\), \(h=Wa\),
\(D=W(B+B^T)W^T\) and \(E=WCW^T\). Omitting the epoch normalization, the
exponent in \(\exp[-(q_0+q_1t+q_2t^2)/2]\) uses

\[
\begin{aligned}
q_0 &= z^Tz,\\
q_1 &= \mathrm{tr}(D)-2z^Tw-z^TDz,\\
q_2 &= \|w+Dz\|^2-z^T(h+Ez)+\mathrm{tr}(E)-\tfrac12\mathrm{tr}(D^2).
\end{aligned}
\]

Each normal contributes a Gaussian in time with mean \(-q_1/(2q_2)\)
and variance \(1/q_2\). Integrating it over all real times gives the mass
and first two time moments before angular summation. A sampled nonpositive
curvature or unrepresentable variance fails explicitly. This reduction is
exact in time for a constant velocity and frozen position covariance with
deterministic velocity. Otherwise it is a local approximation. Use it only
when the epoch is near an isolated event and the expansion is representative
through its contributing duration. A positive sampled curvature cannot
establish either condition.

### Finite windows and numerical work

[`integrate`](../probability/orbital/rates_time.cpp) evaluates the varying
sphere flux on a uniform mesh, then halves the step and reuses old samples
in composite Simpson integration.
Set `max_step_s` to resolve the fastest relevant input variation. The solver
requires two successive changes within the sum of the absolute and relative
allowances. It also requires the final step times the largest sampled
\(\|Wv\|+\|WBW^T\|_F\) to be at most one.

The final mesh is retained. Positive local maxima get separate midpoint
searches. Equal plateaus merge. A boundary peak can indicate that the window
cuts through an event. Brackets and successive changes are diagnostic only.
Narrow features between probes can be missed. Check stability under denser
sampling, tighter angular tolerances and changes to the window.

Each angular order \(n=4,8,\ldots\) uses \(n\) Gauss–Legendre polar nodes
and \(2n\) azimuths. The polar axis opposes the conditional velocity at
zero. For deterministic velocity with a sufficiently small gradient the
inward part of each meridian ends at a unique sign change, found by
bisection. For small nonzero velocity dispersion the integration adds
two narrow polar intervals beside this sign change to resolve the smooth
transition. The [quadrature](../probability/orbital/rates_quadrature.cpp) omits the outward tail beyond
this band. Other cases use the entire sphere. The number of angular nodes counts every
polar interval. Two successive changes must agree and the final order
must be at least \(2R\|W\|_F\). Sharp anisotropy,
small velocity dispersions and rapidly changing support may exceed the
available order. A subnormal rate or unresolved zero is flagged in `Rate::underflow`.
The solver rejects an all-zero history with such a flag.
When \(2R\|W\|_F\) exceeds the order limit in CARA mode, the angular rule
partitions the sphere along principal axes at fixed standard deviations
from the mean. It retains both tails and requires at least order 32 per
panel and two successive changes within tolerance.
For angular integrand \(h\), the effective solid-angle fraction is
\((\int h\,d\Omega)^2 / (4\pi\int h^2\,d\Omega)\). Values near one
indicate nearly uniform contributions. The fraction is zero for a zero rate.

Set `max_order` to a power of two from 8 through 128. Order 8 permits
only one comparison with order 4, so the two successive changes required
for convergence need a limit of at least 16. Time integration
allows at most 20 mesh halvings, 1,000,001 samples and 24 peak iterations
per peak. `max_nodes` counts all surface evaluations across the window.
`max_samples` includes the peak probes. Exhaustion returns an error.
The host API uses dynamic storage. A supplied callback must handle its
own exceptions.

## Scope and checks

The Gaussian rate model draws on the methods in the
[pinned CARA catalog](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd).
Use the separate [orbital Hall methods](hall.md) for two-body propagation,
full joint covariance transport, peak overlap iteration and automatic
window selection. The checks below do not establish flight qualification
or operational validity.

[Tests](../tests/rates.cpp) include a constant-drift sphere, conditional
Gaussian velocities, the all-time disk identity and repeated passages.
For the one-second example, an independent calculation integrated
\(\exp[-(1+t^2)/2]\,u\exp(-ut)/\sqrt{2\pi}\) on
\(-1/2\le t\le1/2,\ 0\le u\le1\) termwise. It gives
0.11848681680687017165965. Turning the relative path around and traversing
the same line twice checks the distinction between the count and probability.

### Provider changes and evidence strength

For known changes pass ordered `rates::Piece` intervals to
`integrate_supported`. Each callback supplies its own one-sided limits.
The work budget is shared. A gap or failed cell remains in `Coverage` with
no total. Each cell preserves its supplied variation bounds and a `Work`
record. A rejected provider call costs one time evaluation. A failed angular
rule costs exactly the nodes it attempted. The next interval receives
the remaining budget. A cell that runs out of budget
reports `Error::work_limit`. The ordinary callback interface returns an
estimate when the mesh converges. Inspect `History::quality` for
the evaluation count, angular change, range flags and availability of a
separate numerical interval.

A validated `Variation` must bound the true rate slope everywhere on that
piece and the absolute error of each computed rate, including the sphere
quadrature, arithmetic and evaluation time. Derive these independently of
the observed mesh. The numerical check uses left endpoint rectangles.
For duration h and left rate f the rate lies between f − e − Lh and
f + e + Lh given node error e and Lipschitz constant L. The lower rate
is clipped to zero and both integrals are accumulated outward. Each step
propagates the feasible rate interval from all preceding mesh nodes before
intersecting the new observation. This catches cumulative drift even when
every neighboring pair agrees. Missing or contradictory bounds leave the
count interval unavailable. The interval depends on the supplied bounds
and covers only the expected entry count.

For explicit truncation analysis, pass a sorted span of `rates::Omission`
as the fifth argument. Each independent upper bound must identify a whole
uncovered interval by its exact original offsets. A partial, duplicate or
overlapping claim fails before any provider call. Omitting a claim keeps
that gap unbounded. `Coverage::omitted_upper` accumulates the upper bounds
outward and stays absent if a provider failed, an interval has no bound or
the sum overflows. It is zero on complete coverage.

`Coverage::supported_numerical` encloses the integral only over evaluated
pieces when their numerical assumptions hold. Even a bounded gap leaves
`Coverage::total` and `Coverage::numerical` absent. None of these fields
accounts for initial occupancy or qualifies an overlap probability.

## Sources

The rate model follows [Pc3D_Hall](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m) and [EphPc](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/EphemerisPc/src/EphPc.m) in
the pinned CARA release, which cite the method as follows.

- Hall, D. T., "Expected Collision Rates for Tracked Satellites," Journal of
  Spacecraft and Rockets, Vol. 58, No. 3, pp. 715-728, 2021
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hall_2021_Expected_Collision_Rates_For_Tracked_Satellites.pdf)).
- Hall, D. T., "Ephemeris-Based Satellite Collision Rates and Probabilities,"
  Journal of Spacecraft and Rockets, Vol. 62, No. 4, pp. 1152-1169, 2025,
  https://doi.org/10.2514/1.A36227
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hall_2025_Ephemeris-Based_Satellite_Collision_Rates_and_Probabilities.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
