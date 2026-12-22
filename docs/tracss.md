<!--
@file tracss.md
@brief Match saved fleet minima to a TraCSS CSieve answer key.
@author Watson
-->
# Compare fleet events with TraCSS

Request the ephemerides and the corresponding CSieve results from the
[Office of Space Commerce](https://space.commerce.gov/dataset-for-conjunction-assessment-verification/).
The spherical and SFSH keys use different screening volumes and hard-body radii.
Use the key for the run you screened. Check the object selection, screening window,
radii and covariance assumptions against the
[TraCSS user’s guide](https://space.commerce.gov/wp-content/uploads/2026/03/Conjunction_Screening_Testset_Users_Guide.pdf)
before interpreting differences.

## Check the workflow offline

The [bundled example](../README.md#screen-all-pairs-and-compare-results) uses
synthetic OCMs and a one-row key. The relative position in meters is
`(30, 0, 100(t − 5))`, with t in seconds after the OCM epoch. The two
isotropic position variances sum to 100 m² per axis. For a combined radius
of 5 m, the [independent calculation](../tests/screen_cli.py) evaluates the
noncentral chi-square CDF at 0.25 with two degrees of freedom and
noncentrality 9. Expect one match at a 30 m miss distance with local disk
Pc ≈ 0.00169977. Agreement with the official TraCSS data remains unverified.

The two synthetic files share 8 s of usable coverage. With `--tracss`,
`fleet.json` and `benchmark.json` report `clipped: 2` and `complete: true`
for that overlap. Add `--require-full-coverage` to the fleet command to
require the entire week. Both commands then return exit 4 and retain the match.

## Screen the ephemerides

Extract the [OCM](ocm.md) files under `ephemerides/`. Keep answer keys and
reports outside that directory. `--tracss` uses EME2000 and a UTC window
from noon January 1 to noon January 8, 2025. Each OCM must provide
`OD_EPOCH`. The filter retains files whose epoch differs from the window
start by strictly less than 14 days in either direction. Each trajectory
of the [same spacecraft](pair_screen.md#spacecraft-identity) participates
against other objects.

For the 10 km sphere, the guide specifies a constant 0.5 m hard-body radius
without saying whether it applies to the pair or each object. This example
assumes 0.5 m **combined** and independent state errors. Confirm those
assumptions before using Pc differences to evaluate the algorithm. If the
radius is per object, replace `--combined-radius-m` with `--radius-m`.

```sh
conjkit fleet ephemerides --tracss --combined-radius-m 0.5 --independent \
  --jobs 4 --progress --out fleet-run
conjkit benchmark tracss --results fleet-run \
  --reference IVV_Releasable_Dataset_Spherical_DefaultHBR.csv.gz \
  --match-window-s 1 --out comparison --json
```

For the Space Flight Safety Handbook (SFSH) case, convert the supplied
mapping to the following CSV format. These example rows are synthetic.
The U, V and W values are half widths in km along the primary object's
radial, in-track and cross-track axes. The mapping already gives half
widths. Include a row for every screened ID, even for secondary-only
objects. Leave all three widths blank for a secondary-only object.
`radius_m` is the individual object's radius in meters.

```csv
id,u_km,v_km,w_km,radius_m
12345,0.4,12,12,0.55
67890,,,,0.25
```

```sh
conjkit fleet ephemerides --tracss --volumes volumes.csv --independent \
  --jobs 4 --progress --out sfsh-run
conjkit benchmark tracss --results sfsh-run \
  --reference IVV_Releasable_Dataset_SFSH_DiscreteHBR.csv.gz \
  --out sfsh-comparison --json
```

Review `fleet.json` for gaps and excluded files. The default maximum spacing
between original state samples is 60 s. Set `--max-gap-s` on the fleet run
only if the interpolation is valid over that interval.

## Build a fleet tile in C++

Use the [fleet search interface](operator.md#screen-all-pairs) with a
positive `Request::tile_ns`. Each `Slice::source` is a zero-based roster
index. Supply one more strictly increasing time edge than arcs, including
the neighboring intervals needed at tile boundaries. Copy the original
normalized arcs with their control bounds. Use a common inertial frame.

Each roster entry represents a separate spacecraft by default. To screen
alternate trajectories for one spacecraft, give all its entries the same
explicit `Source::group` value. Zero is a valid group label. In box mode
set `Request::volumes` and supply positive finite `Source::box_m` half
widths in meters for each primary. Omit the box for a secondary-only
object. The search derives an enclosing sphere from the half widths.
An optional `Source::bound_m` can enlarge the sphere and cannot shrink it.

`Search::make` reports invalid inputs before indexing. The single-threaded
`search` function records the same failure in `Batch::error` and increments
`Batch::unresolved`, even when `issue_limit` is zero. Track unavailable
source intervals separately, as the CLI does in `fleet.json`.

## Match events

The benchmark requires saved fleet results with absolute epochs and EME2000
states. It reads the key twice, once to assign events and once to score them.
It records the SHA-256 of the uncompressed CSV and checks that both passes
used the same bytes.

Each match needs the same satellite IDs in either order and a TCA within
the inclusive time window (default 1 s). Numeric IDs ignore leading zeros.
If either ID has multiple screened trajectories, the key must identify
both files. A unique file name matches by final path component. Repeated
names for an ID require the exact relative path from the fleet directory,
even if only one trajectory produced an event. The `alternative_files`
field in `fleet.json` lists these trajectories by normalized ID. Rerun
older fleet reports if alternatives are missing from the event records
and their paths cannot be recovered.

For competing minima, the assignment maximizes the number of distinct pairs
of events, then minimizes the sum of absolute TCA differences. Ties use
chronological and input order. Miss distance, screening flags and Pc do
not influence selection. Narrow the time window if a single overlapping
group exceeds 32 million candidate matrix entries.

The key may be plain or gzip-compressed CSV. Column names ignore case. For
an extract of Table 5, retain `conj_id` (unique), `obj1`, `obj2`, `epoch`
(UTC, up to nine fractional digits), `min_range` (km) and `Vrel` (km/s).
Use a single `run_id` per file. Include both `obj1_file` and `obj2_file`
when more than one trajectory represents an object. Omit both
`met_criteria1` and `met_criteria2` only when both are true for every event.

## Interpret the report

`comparison.csv` lists matched and missing events in key order, then extra
fleet detections. Blank fields indicate unavailable results.

- TCA, miss distance and speed differences are fleet minus reference, in ms,
  m and m/s. Position and velocity errors are Euclidean norms in m and m/s.
  Each run uses its own TCA, so timing error contributes to state differences.
- Object suffixes follow the key, including when the fleet order is reversed.
  Each optional state block needs all six J2000 components in km and km/s.
  Each optional UVW position covariance needs all six upper-triangle entries.
  Table 5 does not specify covariance units. Supply `--covariance-units m2`
  or `--covariance-units km2` after confirming them. Otherwise these errors
  remain blank. The benchmark rotates the reference block to EME2000 using
  that object's reference state. It reports the Frobenius norm of the
  difference in m² and the ratio to the reference norm when defined.
- CSieve reports Alfano 2004 Pc in `prob`. A blank or `NULL` reference value
  excludes the event from Pc statistics. Zero participates in absolute error
  and threshold counts. Relative error requires a positive reference Pc.
  A flip means only one estimate meets or exceeds a cutoff of 10⁻⁸, 10⁻⁷,
  10⁻⁶ or 10⁻⁴. Each event counts once in `pc_threshold_flips`.

`benchmark.json` gives counts, mean absolute, maximum absolute and root mean
square errors for available measurements, plus the first 100 rows. `complete`
requires complete fleet coverage under the selected window policy and
local Pc for every matched event with a reference Pc. Review the
[coverage counts](operator.md#screen-all-pairs) before interpreting a match.
A null `no_overlap_pairs` means the saved fleet run predates this count.
Check missing and extra counts, directional flag disagreements and numerical
errors separately.

Exit 4 indicates incomplete evidence. Otherwise exit 5 indicates a missing
or extra event, mismatched screening flags or a Pc threshold crossing.
Exit 0 imposes no numerical accuracy bound on Pc.
