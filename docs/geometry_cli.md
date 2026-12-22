<!--
@file geometry_cli.md
@brief Inspect a trajectory and find the minimum separation of a pair.
@author Watson
-->
# Inspect a trajectory and find its closest approach

Run these commands from the repository root after [building the CLI](../README.md#build-and-run).
The [input guide](pair_screen.md#trajectories-and-covariance) describes the
CSV columns, OEM and [OCM](ocm.md) subsets, common inertial frame and
optional covariance.

## Check a single file

```sh
cli=build/presets/cli/conjkit
tracks=examples/screen
"$cli" inspect "$tracks/A.oem"
"$cli" inspect "$tracks/A.csv" --covariance "$tracks/A_cov.csv" --json
```

Both examples have three state samples with steps of 4 and 6 seconds.
`inspect` reports the object ID, format, axes, time span, interpolation,
and counts of segments, state samples and covariance samples. The step
range covers all original state samples within segments. Gaps between
segments are recorded separately. Clipping the analysis interval
leaves these source counts and spacings unchanged. In JSON,
`covariance_dimensions` lists the matrix sizes present in the source.
`position_covariances` counts 3×3 samples and `state_covariances` counts
6×6 samples. To check [spacecraft identity](pair_screen.md#spacecraft-identity),
review `identity_basis`, `originator`, `catalog` and `international_designator`.
For OCM, `od_epoch_utc` gives the orbit determination epoch when supplied.

The covariance interval count shows how much of the selected grid has
bracketing covariance. Missing covariance alone permits a complete geometry
result. A probability calculation requires additional checks.

## Find the closest approach

```sh
"$cli" closest "$tracks/A.csv" "$tracks/B.csv"
"$cli" closest "$tracks/A.oem" "$tracks/B.oem" \
  --start 2025-01-01T00:00:02Z --stop 2025-01-01T00:00:08Z --json
```

Both examples give a 30 m center distance at 5 s, with a relative
speed of 100 m/s. Neither input contains a sample at that instant.
`closest` searches the full usable overlap without a screening radius.
It evaluates the endpoints of each interval and estimates all interior
stationary candidates by subdividing the relative cubic position and
quadratic velocity. A single sign of the Bernstein coefficients of
their dot product excludes interior extrema. The reported time of
closest approach (TCA) is a nominal estimate. Equal computed minima use
the earliest time. A gap can hide a closer approach.

Positions and velocities are secondary minus primary in the declared
axes. For position-only CSV, the velocity is the slope of the linear
interpolant. At a shared knot with two equal minima, the preceding
interval supplies the one-sided velocity. When the primary state defines
radial, transverse and normal axes, `rtn_m` gives the displacement in
those axes. Use [screen](pair_screen.md) to test an actual threshold,
obtain entry and exit brackets or assess collision probability.

From C++, link `conjkit::study` and include `<conjkit/pair_geometry.hpp>`.
The command uses the same search.

```cpp
const auto survey = conjkit::pair_screen::survey(ledger);
if (survey.minimum) report(survey.minimum->tca, survey.minimum->miss_m);
for (const auto& gap : survey.gaps)
    report(gap.begin, gap.end, conjkit::pair_screen::reason_name(gap.reason));
```

`survey` takes one or two normalized tracks and returns the usable interval
count, the merged gaps and, for two tracks, the minimum above.
`pair_screen::relative` gives the relative position, velocity and RTN
displacement at one instant of one interval. A gap carries a
`pair_screen::Reason`. Compare it with an enumerator to decide what to do,
and print it with `reason_name`, which returns the identifier that the
reports use. `find_reason` reads a saved identifier back.

## Select the interval

Use either or both inclusive limits `--start` and `--stop`. For elapsed
`t_s` inputs, supply decimal seconds from the shared origin, with up to
nine fractional digits. For OEM, OCM, `utc` or `tai_ns` inputs, supply UTC
timestamps within the [pinned offset schedule](../apps/conjkit/inputs/trajectory.cpp).
Use `--frame EME2000` to declare those CSV axes or require them on OEM
or OCM inputs. The default CSV frame is GCRF.

```sh
"$cli" closest "$tracks/A.csv" "$tracks/B.csv" --start -1 --stop 3
"$cli" inspect "$tracks/A.csv" --max-gap-s 5 --explain
```

The first command clips the requested start to 0 s and finds a boundary
minimum at 3 s. Add `--require-full-coverage` with either time limit to
return exit 4 if a boundary is clipped.
The second command returns exit 4 because the original 6 s step
exceeds the selected limit. The default `--max-gap-s` is 60 s. A short
window inside a longer rejected step still lacks coverage.

| Situation | Exit status and output |
| --- | --- |
| All selected intervals usable | 0 with `complete: true` |
| Requested boundary clipped | 0 with `full_coverage: false`, or 4 if full coverage was required |
| Interior gap or numerical limit | 4 with `complete: false`, `full_coverage: false`, reasons and any available minimum |
| No positive-duration overlap | 4 with a diagnostic |
| Invalid time, inconsistent axes or reversed limits | 2 with a diagnostic |

`--json` writes nanosecond fields as decimal strings. The `time_basis`
is `elapsed` or `TAI_1970`. Absolute results include UTC labels when
covered by the offset schedule. `requested_start_ns` and `requested_stop_ns`
retain supplied limits, while `begin_ns` and `end_ns` describe the actual
interval. If every interval is unavailable, `tca_estimate_ns` and
`miss_m` are null. `--explain` adds interpretation and recovery advice.
