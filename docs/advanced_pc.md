<!--
@file advanced_pc.md
@brief Select local probability methods, sample projected or orbital contact and integrate entry counts.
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
"$cli" pc "$pair" --method orbital --explain
"$cli" pc "$pair" --method ephemeris --explain
```

The [pair input guide](pair_screen.md) covers OEM, CSV, separate covariance
series, elapsed time and absolute epochs. Use the same Earth-centered
inertial frame for both objects. Each method needs both physical radii and
an explicit assertion of independent Gaussian errors. Use `--independent`
for direct files or `assessment.dependence: independent` in the pair YAML
only when that model is justified.

| Selection | Quantity | Time support |
| --- | --- | --- |
| `auto` | Selected circular integral and comparisons | One local Pc per eligible visit |
| `disk`, `elrod`, `foster`, `principal_circle` | Gaussian mass in the hard-body disk | One local Pc per eligible visit |
| `mc` | Monte Carlo estimate of that same disk mass | Each eligible visit |
| `orbital` | Monte Carlo fraction of trials with any contact | Covered window under Earth two-body dynamics |
| `ephemeris` | Expected number of inward crossings | Covered window on the supplied trajectories |
| `all` | Four disk integrals and the three additional methods, each reported separately | As above |

Use `--method NAME` for one selection or `--methods LIST` for an ordered,
comma-separated comparison. Use `auto` and `all` on their own. Without a
selector the original four-method comparison runs in the order Foster,
Elrod, disk and principal circle. Duplicate method names, including
aliases, are input errors. The names `monte_carlo` and `orbital_mc` also
select `mc` and `orbital`.

## Local selection

For each visit the CLI checks for a unique interior minimum, velocity
samples, sufficient relative speed and valid covariance brackets. It
prepares the same encounter plane for every requested local calculation.
Verify that relative motion is nearly straight and position covariance
nearly constant during the pass. Satisfying the default 1 m/s speed
threshold alone cannot establish these conditions.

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

## Monte Carlo

[Projected sampling](sampling.md) draws positions on the same plane as
the local integrals. [Orbital sampling](orbital_sampling.md) starts from
the first common original state and covariance epoch available in the
covered interval. Both objects need Cartesian velocities, positive-definite
6×6 covariances in their state frame and bound, nonradial orbits. The CLI
builds a block-diagonal joint covariance without repair.

One covariance sample per track suffices for orbital sampling when both
samples and both original states share the same epoch. That epoch can be a
window boundary. Clipping or interpolation alone cannot supply a measured
state or covariance. The orbital model propagates directly from this epoch,
so it needs no covariance brackets. State gaps still rule out a complete
orbital run. The local and ephemeris methods retain their own covariance
interpolation requirements.

The orbital study propagates both sampled states forward or backward from
the selected epoch over the covered window. It uses a point-mass Earth
with gravitational parameter 3.986004418 × 10¹⁴ m³/s², zero additional
guard distance and up to 4,096 search intervals per trial. Check that the
two-body model is appropriate. Propagation ignores other samples, drag,
maneuvers and perturbations. Initial overlap counts as contact, and each
trial contributes at most one hit. An unresolved contact or invalid draw
invalidates the result. The CLI preserves the failed trial index when
the library supplies it.

Choose a fixed sample size before running. The default is 8,192 draws
with seed 1. Valid sizes range from 1 to 1,000,000 per sampled result.
The seed is an unsigned 64-bit integer, stored as decimal text in JSON.
Record the build and platform for replay. Reusing a seed for different
visits can correlate their samples.

Check `analysis.local[].monte_carlo` and `analysis.orbital` for the hits,
trials, fraction and central 95% Clopper-Pearson interval. The separate
`one_sided_upper` is the 95% upper confidence limit. Zero hits still allow
positive risk. These limits address fixed-size sampling noise under the
assumed model. They exclude trajectory, covariance and modeling errors.

## Expected inward entries

The [ephemeris calculation](ephemeris_pc.md) integrates the Gaussian
inward flux over each merged interval. It uses the original mean and
covariance stencils with the library's sampled full-state transport and
an initial integration step of at most 0.25 s. The CSV reader supplies
zero velocity error blocks for a position-only series. If the resulting
covariance curve is inconsistent, the calculation can be unavailable.

`analysis.ephemeris.expected_entries` counts repeated entries. Initial
occupancy alone contributes nothing. The count can exceed one. Converting
it to a probability would require an additional model for passages.
Check the reported evaluation count, underflow, refinement diagnostics
and gaps. Missing segments or incompatible joins leave the total null.

## Incomplete work

Exit 4 retains the available results when any explicitly requested method
fails or required coverage is missing. In automatic mode one successful
integral per visit suffices. Local methods also require at least one
screening visit. The two full-window methods can run even when the nominal
pair stays outside the screen. The screening radius selects visits and
the sum of physical radii defines contact.

With `--out NEW_DIR`, use `pc.json` for the full analysis, including the
ordered registry names in `analysis.methods` when additional methods or
explanations were requested. The encounters CSV contains the local visit
geometry and requested deterministic integrals. The window studies retain
their own scope in JSON.
