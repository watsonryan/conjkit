<!-- @file orbital_sampling.md
     @brief Fixed-size joint-state sampling and continuous contact on two elliptic Kepler orbits.
     @author Watson -->

# Two-body orbital sampling

This library model supports controlled comparisons. For supplied ephemerides
use [window contact](advanced_pc.md#contact-over-a-time-window).

The host-only [orbital sampling API](../probability/include/conjkit/orbital_sampling.hpp)
estimates the probability that two spheres make contact at least once
in a finite window. Every trial draws a pair of simultaneous Cartesian states and
propagates both under a single point-mass gravity model. Repeated passages
in one trial count as a single hit.

Use a common inertial frame and a common initial epoch. Positions are in
meters, velocities in meters per second and the attractor's gravitational
parameter in m³/s². Negative elapsed times propagate backward. A zero-width
window tests a single instant. Supply the combined hard-body radius,
a nonnegative extra separation allowance and an interval budget per trial.
The application must establish that the two-body model is suitable for the
interval. Perturbations, maneuvers, drag, input-frame conversion and
time-varying force uncertainties are outside this model.

## Study design

The twelve components in the joint state are primary position XYZ,
primary velocity XYZ, secondary position XYZ, then secondary velocity XYZ.
The supplied factor \(L\) maps independent standard normals \(z\) to
the displacement \(Lz\), with covariance \(LL^\mathsf{T}\). Each row is
in the units of its state component. Columns may be shared between
objects or between position and velocity. Zero columns are allowed.
This permits deterministic coordinates and exact common-mode errors.

For a supplied symmetric positive-definite covariance, use `cholesky`
to obtain a lower-triangular factor. It checks symmetry exactly, scales
to unit variances and rejects normalized pivots at or below 128 binary64
epsilons. It rejects failed scaling and performs no clipping. A known
singular error model requires an explicit factor.

Link `conjkit::orbital_sampling` for the ground study. This example
represents mirror-image trajectories. The two shared noise coordinates
perturb both initial X positions equally and the two Y velocities oppositely.

```cpp
#include <conjkit/orbital_sampling.hpp>
#include <array>
#include <cmath>
#include <cstdio>

int main() {
    using namespace conjkit;
    using namespace conjkit::orbital_sampling;
    const double c = std::cos(.37), s = std::sin(.37);
    const Pair initial{CartesianState{{c,-s,0},{s,c,0}},
                       CartesianState{{c,s,0},{s,-c,0}}};
    Study plan{initial, {}, {1.,0.,.7,1e-6,0.,128}, 17, 256, .95};
    plan.factor[0][0] = plan.factor[6][0] = .005;
    plan.factor[4][1] = .002;
    plan.factor[10][1] = -.002;
    const auto later = sample(plan, 128, 128);
    const auto earlier = sample(plan, 0, 128);
    if (!later || !earlier) return 1;
    const auto result = aggregate(plan, std::array{*earlier,*later});
    if (!result) return 2;
    std::printf("Hit fraction %.7f, one-sided upper limit %.7f\n",
                result->probability, result->limits.upper);
}
```

The two initial Cartesian states describe synthetic unit-radius orbits
with a gravitational parameter of 1 m³/s². The nominal contact occurs
at 0.37 seconds. On the tested build all 256 sampled trajectories hit
within 0.7 seconds. Shortening the window to 0.1 seconds gives zero hits
and an upper confidence limit above one percent.

## Propagation and continuous contact

For a bound orbit let \(a\) denote the semi-major axis and
\(n=\sqrt{\mu/a^3}\). Put \(c=1-r_0/a\) and
\(s=(\mathbf r_0\cdot\mathbf v_0)/\sqrt{\mu a}\). These are the
initial cosine and sine components of the eccentricity. The change in
eccentric anomaly \(u\) satisfies

\[
u-c\sin u+s(1-\cos u)=nt \pmod {2\pi}.
\]

`propagate` reduces the mean anomaly, brackets the solution within two
radians of that reduced angle and uses safeguarded Newton steps with
bisection. It allows 96 iterations. The Lagrange coefficients recover
position and velocity. Unbound, radial or numerically unresolved ellipses
are rejected, including \(1-e\le128\epsilon\). An elapsed phase at or
above \(1/\epsilon\) in magnitude is outside the supported range.

`contact` uses the pericenter of each sampled ellipse to bound relative
acceleration by \(A=\mu/q_1^2+\mu/q_2^2\). For an interval of duration
\(h\), the exact two-body relative trajectory differs from the linearly
interpolated relative positions by at most \(Ah^2/8\) in exact arithmetic.
Consequently the minimum chord distance plus or minus that envelope
brackets the true minimum distance. A resolved hit at an endpoint or
midpoint also suffices. The search subdivides ambiguous intervals.
It tests at most the requested 1–65,535 intervals using a stack of
64 pending intervals. A potentially unresolved contact at a work or
resolution limit returns `unresolved_contact`. This includes possible
tangencies and prevents an uncertain passage from being counted as clear.

In addition to the caller's `guard_m` the implementation adds
\(512\epsilon a(1+nT)/(1-e)^2\) meters per orbit, with \(T\) the
largest absolute endpoint time. This is an engineering allowance for
floating-point errors. The trajectory bound assumes exact arithmetic.
The numerical allowance has no certified enclosure guarantee for
element formation, the anomaly solve or platform math functions.
Use strict binary64 settings and independently assess the error margin.
Results do not establish clearance or mission-specific reliability.

## Reproducibility and failures

Declare the trial count, seed, factor, dynamics, window and confidence
before sampling. Limits are the same as in [projected sampling](sampling.md),
with up to 34,359,738,367 trials and 1,000,000 trials per shard.
`draw` regenerates one indexed pair. The Philox4x32-10 counter contains
the global trial index and lanes one through six for six Box–Muller pairs.
The plan's seed supplies the key. These lanes are distinct from the
projected disk sampler's lane zero. [SDMC](sdmc.md) and
[numerical simulation](simulation.md) share these six lanes, so matching
seeds and indices can produce correlated estimates across models.
Worker order does not affect trial selection. Retain the compiler, target
and math library for replay.
Finite uniforms, elementary functions and the Gaussian assumption all
limit what can be inferred about extremely small probabilities.

A failed trial rejects the shard with its global index and the reason.
No sample is redrawn, skipped or assigned a hit value on failure. In
particular, an unbound draw from an otherwise plausible Gaussian plan
prevents reporting a result for that partition. `aggregate` requires
sorted, contiguous, disjoint coverage and checks study identity and
counts. It returns the fraction of hits and two separate one-sided
Clopper–Pearson limits through `sampling::clopper_pearson`. Each limit
assumes a fixed number of independent Bernoulli trials. The two endpoints
do not jointly have the stored confidence. Numerical or sampling-model
errors are outside that confidence statement.

[Regression tests](../tests/orbital_sampling.cpp) include 5,000 circular
pairs with independently computed minimum distances, an elliptical
apocenter, a backward-propagation round trip, grazing and between-endpoint
contacts, the fixed-time Maxwell radial distribution, moving correlated
samples and shard validation. These tests do not compare trial results
with an external SDMC implementation.
