<!--
@file multistep.md
@brief Execute all orbital stages conditionally on one common set of physical inputs.
@author Watson
-->

# Automatic orbital study

`multistep::run` starts with a supplied or computed disk probability and
can request Hall calculations or Monte Carlo trials for the same encounter. Inspect
`trace.review`, `trace.adopted` and `trace.pc` together. A selected
Hall result can be an expected entry count with no probability. If a later
stage fails, the trace can retain an earlier estimate for diagnosis.
The [CLI's `pc --method auto`](advanced_pc.md#local-selection) selects
only among local encounter-plane integrals.

Link `conjkit::multistep` and include [multistep.hpp](../probability/include/conjkit/multistep.hpp).
The [orbital example](../examples/visualization/orbital_study.cpp) runs the default
selector, then requests both Hall stages to compare estimates. After
[building the examples](../examples/README.md), run it from the repository root.

```sh
build/examples/bin/orbital_study
build/examples/bin/orbital_study --svg > build/crossings.svg
```

Supply a `Study` with a common TAI epoch, inertial frame and
[Hall encounter](hall.md). Give each object's 6×6 covariance once, in the
axes of its source, and declare those axes in `Study::covariance_basis`.
The cross block always uses the common inertial axes.

| `covariance_basis` | Zero-pattern checks and plane | Orbital stages |
| --- | --- | --- |
| `encounter::Basis::inertial` (default) | Supplied inertial blocks | Supplied inertial blocks |
| `encounter::Basis::rtn` | Supplied blocks in each object's RTN axes | Inertial blocks derived by `run` |

With RTN inputs `run` checks each matrix before rotating it, so one or more
explicit zero velocity rows remain valid. Keep a covariance in RTN when that
is how it was produced. Rotating a singular matrix yourself can turn an
exact null velocity mode into a rounding-level negative eigenvalue. `run`
then returns `Error::covariance` where the RTN input gives a reviewed plane
result.

For an existing CDM, link `conjkit::cdm_multistep` and include
`<conjkit/io/multistep.hpp>`. Its overload takes the parsed message, a
covering UTC offset table, and explicit independence or a full inertial
cross covariance. The CDM needs a combined HBR and both 6×6 RTN covariances.
This overload builds the RTN study above, so both entry points return
identical results for the same encounter. Provider scale factors and density
comments remain unapplied unless the caller opts in. `conjkit::multistep`
itself reads no message format.

Set `Options::covariance_policy` once for the [PcCircle plane](pc.md#fixed-order-and-covariance-policy),
Hall stages and Kepler sampling. It defaults to `pc::CovariancePolicy::cara`
and overrides `orbit.conditioning`. Check `Result::covariance` for the
computed plane's variance changes.

The default [PcMultiStep velocity check](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcMultiStep.m#L967-L1017)
stops after the plane if either object has three zero velocity variances
or nine zero position–velocity covariances. The check uses exact zeros in
the source axes. A zero variance requires the corresponding row and column
to be zero. Inspect `velocity_quality` in primary, secondary order and
`quality_stop`. The trace keeps a valid plane probability, marks it for
review and skips later stages, including forced requests.

When a model explicitly assumes independent position and velocity errors,
set `velocity_check = multistep::VelocityCheck::diagonal` to test only
the velocity variances. `VelocityCheck::none` disables both zero-pattern
checks. Each method still enforces its numerical input requirements.

```cpp
#include <conjkit/io/multistep.hpp>

auto analyze(const conjkit::io::Cdm& message, const conjkit::io::OffsetTable& offsets) {
    conjkit::multistep::Options options;
    options.orbit.probability = conjkit::rates::Probability::single_entry;
    return conjkit::multistep::run(
        message, offsets, conjkit::encounter::Independent{}, options);
}
```

By default, Hall returns only an expected entry count. The example's
single-entry model equates that count with the probability of an entry
by assuming each realization enters the sphere at most once. A Poisson
model is also available. See [entry counts](rates.md) for the assumptions.

## Shared density uncertainty

When the two marginal covariances already include density uncertainty,
use the original message sensitivities to specify a shared driver.
The default correlation is one. Set it explicitly when the physical
model calls for a different value in [−1, 1].

```cpp
#include <conjkit/io/multistep.hpp>

namespace ms = conjkit::multistep;
std::expected<ms::Result, ms::Error>
analyze_density(const conjkit::io::Cdm& message, const conjkit::io::OffsetTable& offsets) {
    auto density = ms::density_from_cdm(message);
    if (!density) return std::unexpected(density.error());
    ms::Options settings;
    settings.density = *density;
    return ms::run(message, offsets, conjkit::encounter::Independent{}, settings);
}
```

The independence argument declares zero
additional cross covariance. A density model and a nonzero supplied
cross block cannot both apply. Missing metadata on either object or
incompatible frames produce an error. To inspect the single response
available on a partially populated message, use
`density_driver(object, encounter::Basis::inertial)`. The independent
calculation still accepts a message with only one density response.

The helper retains each object's RTN components. The plane calculation
rotates and scales the sensitivities with compensated arithmetic before
factoring the joint covariance. The orbital stages use the inertial
six-component responses. Position and velocity are instantaneous
projections in their respective RTN axes. Hand-built `Density` values
default to inertial axes for compatibility. Use `basis = encounter::Basis::rtn`
only for unrotated inputs.

The trailing `basis` field changes the layout of `Density` and `Options`.
The trailing `covariance_basis` field changes the layout of `Study`.
Rebuild consumers compiled against older headers when updating the library.

## Selection and evidence

- `hall::assess` supplies the duration, offset, accuracy, log correction and
  available diagnostic proxy. Keep the corresponding plan inputs empty.
  [Selection controls](sequence.md) cover supplied estimates, recomputation,
  proxy diagnostics, exact cutoffs, force, prevent and extended windows.
- Set `plan.integral` to `sequence::Mode::force` to request both Hall
  stages. Use `plan.recompute` to recalculate a supplied plane estimate.
  Covariance and adoption rules still apply. Set `plan.full_window` for an
  explicit segment choice or `orbit.window` for exact time limits.
  Each attempted stage retains its result or error. Skipped stages are empty.
  `integral_work` preserves the attempted window and the quadrature cost
  even when the integral failed.
- To request a rate history for a plot, supply `diagnostic_samples` as a
  separate positive cap. The selector runs once. If it already attempted
  integration, use its result and cost. Otherwise a separate calculation
  on the prepared distribution populates `diagnostic` and `diagnostic_work`
  when the inputs permit it. These fields cannot change the trace. A plan
  preventing integration conflicts with a diagnostic request.
- An all-zero cross block specifies independence. Prescribed primary-row
  cross terms enter the common covariance. Alternatively supply `density`
  with both six-component response vectors, their basis and fractional
  uncertainties. This checks the residual covariance of each object and
  records the derived cross block. Stage switches permit controlled
  comparisons with independence. The precision and distribution assumptions
  for a supplied prior remain the caller's responsibility.
- To enable sampling, specify a policy and a fixed workload.
  For example, use `plan.sample = sequence::Mode::force` with
  `sampling = multistep::Trials{.seed = 17, .trials = 100000}`.
  Set an explicit trial window or inherit the requested integration window.
  Otherwise the study expands the analytical interval threefold with
  a 180-second minimum span and clips to the available orbital segment.
  A flagged 3D result requests the whole segment. A failed integration and
  unusable reduction can require an explicit window.
- [Simple dynamics](sdmc.md) uses an equinoctial Gaussian for each Kepler
  orbit by default. For independent Kepler draws under the CARA policy,
  `sampling_covariance` records each element spectrum before and after
  negative eigenvalues are set to zero. Correlated draws and strict mode
  require a positive definite joint covariance. Setting
  `orbital_elements = false` draws Cartesian errors.
  The two linear modes draw Cartesian errors. Coordinate choice affects
  the nonlinear distribution, particularly for large along-track spreads.
  [Numerical simulation](simulation.md) uses a Cartesian ensemble with the
  requested force and integration settings. Both record hits, central and
  marginal limits and timing diagnostics. The common precision policy
  `plan.sample_relative_target` overrides the native trial option when
  specified. Otherwise the native option supplies the target.
- For an [external simulation](bfmc.md), independently pin the ordered
  archive IDs, event and manifest digest in `identity`. The selector compares
  them with the request and checks the TCA and combined radius. The
  product reader checks the bytes against the pinned digest and validates
  the trial window and counts.
  The caller is responsible for associating archive IDs with physical objects
  and verifying the manifest's meaning.
- Set `plan.sample_relative_target` explicitly for imported counts. Only a
  positive fraction meeting the central interval criterion can replace the
  previous selection. `trace.precision` records the outcome. For one trial
  with no hits the fraction is zero and the one-sided 95% upper limit is
  0.95. The analytical result remains in the trace, and review is required.

See the [coverage record](coverage.md) for the external routing comparison.
The [integrated tests](../tests/multistep.cpp) cover stage errors, count-only
results, shared uncertainty, empirical precision and external product binding.

## Sources

The reference implementation is [PcMultiStep](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcMultiStep.m) in the pinned
CARA release, which cites the method as follows.

- Hall, D. T., Baars, L. G., and Casali, S. J., "A Multistep Probability of
  Collision Computational Algorithm," AAS 23-398, 2023
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hall_etal_2023_A_Multistep_Probability_of_Collision_Computational_Algorithm.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
