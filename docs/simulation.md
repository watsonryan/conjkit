<!-- @file simulation.md
     @brief Configure and verify the from-epoch perturbed numerical Monte Carlo simulator.
     @author Watson -->

# From-epoch numerical Monte Carlo

Use numerical Monte Carlo when perturbations before or during the
observation window can change the encounter. The simulator draws both
Cartesian states at their common epoch, propagates them to the start of
the window and searches every accepted step through the end of the window.
A trial counts as a hit if the objects make contact at least once in that
window.

Link `conjkit::probability` and include
[simulation.hpp](../probability/include/conjkit/simulation.hpp). For trials computed
elsewhere, see the [external product reader](bfmc.md).

## Physical inputs

Supply centered inertial SI states with Z along the body's symmetry axis.
The window contains the central gravitational parameter in m³/s², signed
start and end offsets in seconds, combined radius in meters, separation
guard in meters and search budget. Positive and negative elapsed times
are supported. A full covariance at the input epoch or an explicit
square root defines one joint Cartesian state distribution. See
[simple dynamics sampling](sdmc.md) for correlations, the fixed trial
contract and time bins.

The default force includes central gravity and Earth-like J2. Set
`j2 = 0` for the point-mass limit. Configure the other terms using
`simulation::Model`.

| Term | Model and assumptions |
| --- | --- |
| Zonal gravity | Unnormalized J2, J3 and J4 around a fixed symmetry axis, with the supplied equatorial reference radius |
| Drag | Exponential density as a function of radial height, rigid atmospheric rotation around Z and independent drag coefficient times area per mass |
| Third-body gravity | Two optional differential point-mass sources. Each accepts an inertial relative state with constant velocity or an elliptic ephemeris under the specified orbit parameter |
| Radiation pressure | Full illumination, directed away from a linearly moving Sun, scaled by inverse square distance and the spacecraft acceleration at one AU |

Only configured forces contribute. Check the validity of the ephemerides,
density approximation and illumination assumption over the entire coast
and search interval. The model omits eclipses, tesseral harmonics,
maneuvers, random force histories and evolving attitude. The two
spacecraft share the environmental model and retain distinct force
coefficients. Sampling uncertainty covers only the input state
distribution.

```cpp
#include <conjkit/simulation.hpp>
#include <cmath>
#include <cstdio>

int main() {
    using namespace conjkit;
    namespace sim = simulation;
    constexpr double mu = 3.986004418e14;
    constexpr double radius = 7.e6;
    sim::Model model{};
    const double q = model.reference_radius_m / radius;
    const double speed = std::sqrt(mu / radius * (1. + 1.5 * model.j2 * q * q));
    const double phase = speed * 180. / radius;
    const double c = std::cos(phase), s = std::sin(phase);
    sim::Pair pair{CartesianState{{radius*c, -radius*s, 0.}, {speed*s, speed*c, 0.}},
                   CartesianState{{radius*c, radius*s, 0.}, {speed*s, -speed*c, 0.}}};
    sim::Study plan{{pair, {}, {mu, 179., 181., 10., 1e-5, 512}, 51, 4096, .95}, model};
    plan.ensemble.factor[8][0] = 15.;
    auto result = sim::run(plan);
    if (!result) return 1;
    std::printf("Pc %.7g, central interval [%.7g, %.7g]\n",
                result->probability, result->central.lower, result->central.upper);
}
```

In this [synthetic case](../tests/simulation.cpp), trial 2511 passes
about 0.90 mm outside the combined radius. The example's 10 µm guard
resolves the miss. A 1 mm guard spans the contact threshold, so the
simulator reports the trial as unresolved.

## Numerical controls

`acceleration` evaluates one object's forces. `propagate` integrates a
pair with no encounter search. `evaluate` takes a deterministic pair and
an observation window. `trial` reproduces a particular indexed draw and
includes the sampled states, closest states, event times and step counts.
`sample`, `aggregate` and `run` share the fixed-size
[partition and confidence contract](sdmc.md#timing-partitions-and-confidence).
The product of the trial count and the maximum steps per trial must fit
in a 64-bit unsigned counter. The worker rejects larger budgets before drawing.

The integrator compares one classical Runge–Kutta step with two half
steps, using their difference divided by 15 for the leading local error
and extrapolating the accepted state. The component tolerance is the
absolute position or velocity scale plus the relative tolerance times
the larger endpoint magnitude. The default absolute scales are 1 µm and
1 nm/s. The relative scale is 10⁻¹⁴ and the step ceiling is 20 seconds.
An independent half-step comparison also checks the midpoint of the
dense trajectory. Rejected steps count against the per-draw integration
budget, including the coast.

Accepted endpoints and their velocities and accelerations define a
quintic Hermite segment. Bernstein derivative control points give bounds
on relative acceleration and jerk throughout the interpolant. The
[continuous search](sdmc.md#continuous-encounter-search) can resolve a
crossing with both endpoints outside the sphere. The step size and the
event time tolerance control different errors. Tighten both and repeat
the same indexed draws to study convergence. The local error estimator
does not bound accumulated integration error or physical model bias.
Choose an independent separation guard where those uncertainties matter.
A contact classification inside the guard, a singular force, a failed
integration or a search limit invalidates the study.

## Validation

[Tests](../tests/simulation.cpp) compare a circular equatorial J2 orbit
with its closed form, an inclined point-mass orbit with Kepler propagation,
and individual perturbations with direct force balances. A 1 cm sphere
crossing after more than 1,000 seconds of J2 propagation checks continuous
entry between numerical endpoints. Further tests cover signed time,
initial overlap, zero-width windows, fixed-seed normal displacements,
partition independence and failure propagation. Another 200
[seeded elliptic passages](../tests/sdmc_cases.hpp) require correct
contact decisions and less than 10⁻⁷ m error at the known minimum in
the synthetic unit-radius system.

[The independent reference](../validation/simulation_reference.py) uses
60-digit Python decimal arithmetic, explicit monomial gradients of the
gravity potential, direct third-body subtraction and extrapolated
modified midpoint integration. Run `python3 -B validation/simulation_reference.py`
to regenerate the 1,800 second checkpoint with all four types of forces.
The script requires 60 and 30 second extrapolation schedules to agree
within 10⁻¹⁴ in every SI component. The C++ regression checks the default
trajectory against that checkpoint to 10 µm and 10 nm/s per component.
With a 5 second step ceiling it checks 1 µm and 1 nm/s. These are
synthetic case tolerances. Operational qualification and equivalence to
a separate organization's brute-force simulator require additional
observations and independent trajectory evidence.
