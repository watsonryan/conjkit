<!-- @file sdmc.md
     @brief Plan, run and interpret native simple dynamics and Kepler Monte Carlo studies.
     @author Watson -->

# Simple dynamics Monte Carlo

SDMC estimates the probability of at least one contact in a closed time
interval under linear or two-body motion. Each pair of trajectories
contributes one hit at most, including pairs that overlap at the start.
Only the two Kepler solvers support equinoctial state errors.

Link `conjkit::probability` and include [sdmc.hpp](../probability/include/conjkit/sdmc.hpp).

## Study design

Use a common inertial Cartesian frame and epoch. Provide meters, seconds,
m/s and m³/s². Specify signed start and end offsets from the epoch, the sum
of the hard-body radii, an extra separation guard and a search budget per
trial. Positive gravity is required in the shared plan. Rectilinear
propagation uses only the velocities and elapsed time.

| Dynamics | State errors | Continuous trajectory |
| --- | --- | --- |
| `two_body` | Cartesian or equinoctial | Elliptic motion from Kepler anomaly increments |
| `alternate` | Cartesian or equinoctial | Elliptic motion from eccentric longitude in equinoctial elements |
| `rectilinear` | Cartesian position and velocity | Constant velocity after perturbation |
| `position_only` | Cartesian position | Constant nominal velocity |

The [joint state sampler](orbital_sampling.md) consumes a 12×12 square
root in primary position XYZ, primary velocity XYZ, secondary position
XYZ, secondary velocity XYZ order. Each column multiplies a shared
standard normal. A factor can represent deterministic coordinates or
exact common modes. `joint_factor` accepts two positive definite Cartesian
marginals and an optional cross block with primary rows and secondary
columns. For a shared density error, pass the validated
[`uncertainty::cross_covariance`](uncertainty.md) result as the cross block.
Each marginal already includes its own density contribution. Applying
the same contribution again changes the distribution.

A direct `sdmc::Study` uses Cartesian Gaussian coordinates by default.
For long along-track uncertainty, the orbital curvature matters even
when velocities change very little. A Cartesian tangential displacement
of length $s$ shifts the radius of an initially circular orbit by about
$s^2/(2r)$. A Gaussian phase displacement on the same circle preserves
the radius. Use `equinoctial` to map selected objects' covariance factors
through the inverse epoch Jacobian, then sample a Gaussian in those
coordinates. The transformation preserves first-order correlations
including shared columns between objects. Nonlinear sampling changes the
probability model.

For independent Kepler draws, call
`prepare_kepler(study, {primary, secondary}, audit)` with two symmetric
6×6 Cartesian covariances. Leave the factor and element means empty.
The [CARA Kepler algorithm](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/MonteCarloPc/Pc_MC_Kep2body_parallel.m#L170-L222)
maps each covariance into element coordinates, then sets negative
eigenvalues to zero. This changes the sampled distribution. Check
`KeplerAudit::objects` for the original and adjusted spectra and the
number of clipped modes per object. These eigenvalues depend on the
element coordinates and units. A zero Cartesian covariance row stays
deterministic under the linearized transformation.

Pass `pc::CovariancePolicy::strict` as the final argument to reject
nonpositive element eigenvalues. For shared errors use `joint_factor`
and `equinoctial`. Factoring each object separately would discard their
correlation. Equivalent square roots can produce different draws with
the same seed because they assign different directions to each normal.

The element sum retains its binary64 rounding residual. After the nonlinear
conversion, the epoch Jacobian maps that residual to Cartesian units. This
preserves a small angular perturbation even when adding it to a large mean
longitude leaves the leading component unchanged.

The following synthetic example has unit circular orbits with opposite
angular velocities. The secondary's one-sigma tangential and velocity
components arise from the same 0.1 rad angular error.

```cpp
#include <conjkit/sdmc.hpp>
#include <array>
#include <cstdio>

int main() {
    using namespace conjkit;
    using namespace conjkit::sdmc;
    Pair pair{CartesianState{{1., 0., 0.}, {0., 1., 0.}},
              CartesianState{{1., 0., 0.}, {0., -1., 0.}}};
    Study cartesian{{pair, {}, {1., -.04, .04, 1e-5, 0., 512}, 57, 32768, .95}};
    cartesian.ensemble.factor[7][0] = cartesian.ensemble.factor[9][0] = .1;
    cartesian.options.bins = 8;
    auto study = equinoctial(cartesian);
    if (!study) return 1;
    const auto a = sample(*study, 0, 16384);
    const auto b = sample(*study, 16384, 16384);
    if (!a || !b) return 2;
    const auto out = aggregate(*study, std::array{*a, *b});
    if (!out) return 3;
    std::printf("Pc %.7g, central interval [%.7g, %.7g]\n",
                out->probability, out->central.lower, out->central.upper);
}
```

For a directly specified element distribution, set the corresponding
`Study::elements` mean and supply all six of its factor rows in element
units. Its Cartesian nominal state is ignored. The order is mean motion
in radians per second, eccentricity components af and ag, tilt coordinates
chi and psi, then mean longitude in radians. The south chart first rotates
the Cartesian axes by π around X. In chart axes and with angular momentum
vector h, chi is hₓ/(|h| + h_z) and psi is −hᵧ/(|h| + h_z). The north chart
uses the original axes. The automatic transform uses the Hall convention and selects the south
chart only near the singularity of the north chart.

## Continuous encounter search

`evaluate` accepts a prepared Cartesian draw. `trial` recreates one draw
by index. Both return the initial and closest Cartesian states, time of
closest approach, separation, initial overlap flag and first entry time.
A zero-width window tests a single instant. The linear solver projects
the relative position onto the relative velocity direction and clamps
the result to the interval. A zero relative velocity leaves a constant
separation. The closed sphere includes a resolved linear tangency.

The Kepler solvers use independent anomaly equations for the same bound,
nonradial orbit model. The search bounds relative acceleration by the sum
of the pericenter accelerations. A field-difference bound tightens the
enclosure for close pairs. For relative position r and velocity v, the
slope of half the squared range is $g=r\cdot v$. The identities
$g'=v\cdot v+r\cdot a$ and $g''=3v\cdot a+r\cdot j$, with relative
acceleration a and jerk j, allow the search to isolate monotone intervals,
minima and maxima. Bracketed entries are refined on decreasing branches.
The derivative bound also checks the minimum against the hard-body
radius independently of the requested time resolution. Unresolved
contacts, exceeded search budgets or unsupported draws invalidate the
worker. No failed draw becomes a miss.

The search uses the full-window roundoff allowance to prune intervals.
At each candidate it uses the phase traversed from the initial epoch to
that point. Close to the epoch, a grazing case can still fall within this
allowance. Both solvers can then evaluate position through jerk
and velocity through acceleration and jerk directly from the sampled state.
For pericenter radius q, gravitational acceleration g there and escape
speed v, the fourth position derivative has norm at most 25 g (v/q)².
This bounds the Taylor remainders using elapsed time to the fourth power
for position and the third power for velocity. The local test includes
roundoff allowances and the original user guard. It applies only when
tighter than the full-window estimate. The search keeps the smallest
lower and upper distance bounds separately across passes.

## Timing, partitions and confidence

- `run` executes the declared count. Workers can call `sample` in
  parallel, with a maximum of one million trials per worker call.
  The shared Philox key and global index determine each draw. Sort
  worker results by first index before calling `aggregate`. It checks
  study identity, ordered coverage and histogram consistency.
- `statistics.first` counts the first entry in each trial.
  `statistics.all` counts every entry. Both include initial overlap at
  the left endpoint. Subtract `initial_overlaps` from bin zero to remove
  those events. Up to 64 uniform bins cover the window, with the final
  endpoint included. `contacts / trials` estimates the expected number of
  entries and can exceed one.
- `limits` accepts observed Bernoulli counts and coverage.
  `sigma_limits` uses the central Gaussian coverage implied by a positive
  number of standard deviations. Both return separate one-sided
  Clopper–Pearson limits and an equal-tailed central interval. For
  example, `limits({n, result.statistics.first[i]}, .95)` evaluates one
  bin. Repeated entries are dependent. Applying a binomial interval
  to all-entry counts is invalid.
- `plan_trials` starts with a normal approximation and increases the count
  until exact central limits at rounded expected hits satisfy both
  relative errors or the cap is reached. It returns a prospective design.
  Realized precision can differ. Inspect `meets_target` after a fixed
  study and inspect `usage` for boundary observations and distribution
  assumptions. No automatic extension or stopping based on observed hits
  is used. For zero hits use the one-sided upper limit. See
  [sampling](sampling.md) for zero-hit sizing.

## Evidence and scope

[Regression checks](../tests/sdmc.cpp) include exact linear contacts, a
projected isotropic normal with Rayleigh disk mass, opposing circular
orbits with repeated contacts, an inclined shallow minimum, limits,
correlated errors, and complete and malformed partitions. In the angular
example, the probability within ±0.04 s equals the Gaussian probability
of an absolute initial angle below $0.08+2\arcsin(10^{-5}/2)$, up to
periodic tails more than 60 standard deviations away. The stochastic
tests allow five binomial standard deviations for their fixed seeds.

A [seeded elliptic sweep](../tests/sdmc_cases.hpp) places a secondary
pericenter at unit radius plus a known offset, aligned with a circular
primary of radius one. The triangle inequality makes that offset the
global minimum. Both Kepler solvers must match all 3,000 minima within
10⁻⁸ m. Both solvers and a separate chord search must return all 1,451
hits and 1,549 misses correctly.

[SDMC](../probability/monte_carlo/sdmc.cpp) and [numerical simulation](simulation.md) use the
same [joint state sampler](orbital_sampling.md). Reusing a seed and trial
index pairs the draws across solvers. Treat the resulting estimates as
dependent. These checks do not establish agreement with the external SDK's
draws, worker traces or event times.

## Sources

The reference implementation is [Pc_SDMC](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc_SDMC.m) in the pinned CARA
release. Its header refers to Hall (2018), which the pinned sources cite as
follows.

- Hall, D. T., Casali, S. J., Johnson, L. C., Skrehart, B. B., and Baars, L. G.,
  "High Fidelity Collision Probabilities Estimated Using Brute Force Monte
  Carlo Simulations," AAS 18-244, 2018
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hall_etal_2018_PofC_Estimates_Using_BFMC.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
