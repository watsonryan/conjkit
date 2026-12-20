<!--
@file advanced_pc.md
@brief Choose a local probability, full-window contact estimate or expected entry count.
@author Watson
-->
# Choose a probability method

Start with the [synthetic pair](../examples/screen/encounter.yaml) from the
repository root. Its supplied trajectories pass within 30 m at 5 s. The
combined radius is 5 m. The position errors are independent, giving a
relative standard deviation of 10 m along each axis at closest approach.

```sh
cli=build/presets/cli/conjkit
pair=examples/screen/encounter.yaml
"$cli" pc "$pair" --method auto --explain
"$cli" pc "$pair" --methods all --trials 8192 --seed 17 --json --out pc-results
"$cli" pc "$pair" --methods disk,mc --trials 100000 --seed 17
"$cli" pc "$pair" --method ephemeris --explain
```

The [pair input guide](pair_screen.md) covers OEM, CSV, separate covariance
series, elapsed time and absolute epochs. Use the same Earth-centered
inertial frame for both objects. The local and ephemeris methods need both physical radii and
an explicit assertion of independent Gaussian errors. Use `--independent`
for direct files or `assessment.dependence: independent` in the pair YAML
only when that model is justified.

| Selection | Quantity | Time support |
| --- | --- | --- |
| `auto` | Selected circular integral and comparisons | One local Pc per eligible visit |
| `disk`, `elrod`, `foster`, `principal_circle` | Gaussian mass in the hard-body disk | One local Pc per eligible visit |
| `mc` | Monte Carlo estimate of that same disk mass | Each eligible visit |
| `trajectory_mc` | Fraction of draws with contact under a joint Gaussian error model | Entire window on the supplied paths |
| `ensemble` | Fraction of supplied pairs with contact | Same window for every pair |
| `ephemeris` | Expected number of inward crossings | Covered window on the supplied trajectories |
| `all` | Four disk integrals, projected `mc` and `ephemeris` | Separate results for visits and entries |

Use `--method NAME` for one selection or `--methods LIST` for an ordered,
comma-separated comparison. Use `auto`, `all`, `trajectory_mc` and `ensemble` individually. Without a
selector the original four-method comparison runs in the order Foster,
Elrod, disk and principal circle. Duplicate method names, including
aliases, are input errors. The name `monte_carlo` also selects `mc`.

## Local selection

For each visit the CLI checks for a unique interior minimum, velocity
samples, sufficient relative speed and valid covariance brackets. It
prepares the same encounter plane for every requested local calculation.
Verify that relative motion is nearly straight and position covariance
nearly constant during the pass. Satisfying the default 1 m/s speed
threshold alone cannot establish these conditions.

The default `--covariance-policy cara` applies [method-specific variance
floors](pair_screen.md). Check `covariance.remediated` before interpreting
a difference between methods as quadrature error. Clipping changes the
distribution used by the integral. The original eigenvalues and adjusted
values are in m². `--covariance-policy strict` disables clipping.

`auto` prefers the [adaptive disk integral](pc.md), which also has a
closed form for a centered isotropic Gaussian. If it fails, the first
successful calculation in the order [Elrod](elrod.md), [Foster](foster.md)
and principal circle supplies the estimate. The other successful estimates
remain available for comparison. The example gives a local Pc of about
0.00170. Inspect each visit separately. Adding the probabilities across
visits would require information about their dependence.

`--explain` shows assumptions, numerical work and reasons for missing
results. In `pc.json`, `visits[].estimates` holds the individual integrals.
`analysis.local[]` uses one-based visit numbers. For `auto`, read
`selected`, `pc` and `reason` together. The final refinement change,
adaptive fallback flag and spread between methods help diagnose
numerical sensitivity. They provide no certified error bound.

## Contact over a time window

A trial is a hit if the center separation reaches the sum of the radii at
any time in the closed window. Screening checks between samples, counts an
initial overlap and counts repeated encounters once. The methods below use
the supplied interpolants, including any realized maneuvers. Neither
repropagates the paths or adds embedded covariance to the error model.

```sh
dir=examples/screen
"$cli" pc "$dir/trials.yaml" --method ensemble \
  --primary-radius-m 2 --secondary-radius-m 3 --out trials --html
"$cli" pc "$dir/A.csv" "$dir/B.csv" --method trajectory_mc --factors "$dir/modes.yaml" \
  --primary-radius-m 2 --secondary-radius-m 3 --trials 8192 --seed 17 --json
```

**Supplied realizations.** Each row in [trials.yaml](../examples/screen/trials.yaml)
has a unique `id` and paired `primary` and `secondary` files. Paths resolve relative
to the manifest. Use the same ordered objects, frame, time convention and
window across all draws. For CSV, the caller establishes object identity and
the shared time origin. Use `--start` and `--stop` to specify a common subwindow
when spans differ. Both objects must cover the window in every row.

The example uses two deliberately chosen paths with 30 m and 4 m misses.
The fraction is 1/2. Add `--iid` only for a fixed set of independent,
identically distributed, unweighted draws from one joint model. Dependence
between objects within a draw is allowed. A set of scenarios, weighted
samples or an adaptively stopped simulation does not justify a binomial interval.

**Joint Gaussian errors.** Each row in [modes.yaml](../examples/screen/modes.yaml)
gives one column of a joint error factor. Each file uses the corresponding
path's CSV state columns, frame and time basis. Values are displacements
in meters and their rates in m/s. Match the original sample epochs, including
the knots bracketing clipped endpoints. Omit velocity columns for a linear
position chord. Supply explicit zeros for a mode absent on one object.
This method requires one continuous segment per object in the window.

Conjkit draws a single vector of independent standard normals `z` per
trial. At epoch `t` it adds `F_i(t) z` to object `i` before interpolation.
The cross-covariance between two objects or epochs is `F_i(t) F_j(u)^T`.
Individual 6×6 covariances do not specify it. For linearized dynamics the
columns can come from a state transition matrix times the initial joint
covariance factor. Include extra columns for subsequent process noise when
the physical model requires it.

The example uses one shared X displacement with loadings 2 m and 12 m.
The miss at 5 s is `abs(30 + 10 z)` meters. The exact contact probability
is `Φ(-2.5) − Φ(-3.5) ≈ 0.005977`. This one-dimensional error model differs
from the isotropic OEM example above.

**Numerical propagation.** The [C++ interface](../study/include/conjkit/trajectory_mc.hpp)
accepts a paired trajectory generator. Link `conjkit::study` and call
`trajectory_mc::run`. The [optional dynamics adapter](../adapters/astro/README.md)
uses the same draw for both objects' orbit determination states, force parameters
and shared errors. Use `trajectory_mc::refine` to compare individual decisions
after tightening integration tolerances and reducing output spacing.

**Results.** The window methods write `pc.json` and `summary.csv` with
`--out`. External trials retain each decision. Generated trials identify
individual failures by zero-based index. Any missing coverage, failed draw or
unresolved contact suppresses the fraction and interval and returns exit 4.
No trial is dropped. The former `orbital` selector is retired because it replaced
the supplied motion with a two-body orbit.

## Sampling uncertainty

[Projected Monte Carlo](sampling.md) estimates the local disk integral.
Its results are in `analysis.local[].monte_carlo`. The two contact methods
report the window fraction at the top level. For generated draws set the
trial count before running (1 to 1,000,000, default 8,192). The unsigned
64-bit seed defaults to 1. Reusing it can correlate results across visits.

For independent trials, `interval` is the central 95% Clopper–Pearson
interval. The separate `one_sided_upper` is the 95% upper confidence limit.
Zero hits still allow positive risk. These limits address sampling error
under the assumed model. They exclude trajectory and model errors.

## Expected inward entries

The [ephemeris calculation](ephemeris_pc.md) integrates the Gaussian
inward flux on the supplied trajectories, with an initial step of at most
0.25 s. The default `--ephemeris-model full-state` requires a 6×6 matrix
at each end of both objects' covariance brackets. A 3×3 matrix leaves
velocity covariance and position–velocity cross-covariance unknown.
Explicit zeros in a 6×6 matrix declare zero values for those entries.

Use `--method ephemeris --ephemeris-model cara` for the orbital calculation.
Each continuous arc needs at least five synchronized Cartesian states and
6×6 covariances per object, with no conflicting interpolation declaration.
The supplied states define the mean motion, including any maneuvers. A
two-body state transition transports the **covariance** between samples.
The JSON record `analysis.ephemeris.covariance` counts search interpolation
choices, eigenvalue changes and directional velocity limits. A failed
orbital calculation leaves the count unavailable.

If both objects have only 3×3 covariances, use the following command
only when the [position-only error model](ephemeris_pc.md#position-only-error-model)
fits the encounter.

```sh
dir=examples/screen
"$cli" pc "$dir/A.csv" "$dir/B.csv" --independent \
  --primary-radius-m 2 --secondary-radius-m 3 \
  --primary-covariance "$dir/A_cov.csv" --secondary-covariance "$dir/B_cov.csv" \
  --method ephemeris --ephemeris-model position-only --explain
```

This model interpolates position covariance linearly and assumes zero
relative velocity dispersion conditional on relative position. Position samples
alone cannot establish that assumption. The equivalent `--config` setting
is `pc: {ephemeris_model: position-only}`. Mixed 3×3 and 6×6 inputs can
support local Pc. Neither entry model can use a mixed bracket.

JSON records `analysis.ephemeris.covariance_model` and `analysis.assumptions`.
For each unavailable interval, `gaps[].objects` gives separate reasons
for the primary and secondary when their inputs are missing or incompatible.
`missing_velocity_covariance` means full-state transport needs more data.
`unexpected_velocity_covariance` means the reduced model would discard
supplied velocity information.

`analysis.ephemeris.expected_entries` counts repeated entries. Initial
occupancy alone contributes nothing. The count can exceed one. Converting
it to a probability would require an additional model for passages.
Check the reported evaluation count, underflow, refinement diagnostics
and gaps. Missing segments or incompatible joins leave the total null.

## Incomplete work

Exit 4 retains the available results when any explicitly requested method
fails or required coverage is missing. In automatic mode one successful
integral per visit suffices. Local methods also require at least one
screening visit. Window calculations can run even when the nominal
pair stays outside the screen. The screening radius selects visits and
the sum of physical radii defines contact.

For local and entry calculations, `--out NEW_DIR` writes `pc.json` with the
ordered registry names in `analysis.methods` when additional methods or
explanations were requested. The encounters CSV contains the local visit
geometry and requested deterministic integrals. The window studies retain
their own scope in JSON.
