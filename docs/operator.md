<!--
@file operator.md
@brief Run the installed CLI, reuse options and review offline reports.
@author Watson
-->
# Run and review an encounter

After [building the CLI](../README.md#build-and-run), run these commands
in a writable directory. They use two bundled synthetic OEMs. The example
passes within 30 m at 5 s, leaving 25 m of nominal surface clearance.

```sh
conjkit --version
conjkit demo --open
conjkit init tracks
conjkit inspect tracks/A.oem
conjkit closest tracks/A.oem tracks/B.oem
conjkit screen tracks/A.oem tracks/B.oem --config tracks/conjkit.yaml --explain
conjkit pc tracks/encounter.yaml --methods all --out estimates --html
conjkit render estimates --out review --open
```

`demo` saves a report in `conjkit-demo`. Use `--out NEW_DIR` to change the
destination. Omit `--open` on a server. The viewer runs offline in a
browser with JavaScript enabled. `--version` reports the release,
Git revision when available at build time, compiler and SHA-256 of the
readable executable on macOS and Linux.

## Screen all pairs

```sh
conjkit fleet tracks --screen-radius-m 100 --combined-radius-m 5 \
  --independent --jobs 2 --progress --out all-pairs --html
```

`fleet` reads CSV, OEM and [KVN OCM](ocm.md) files recursively. Extract
archives first and supply at least two trajectories. Keep reports and
reference files outside the input directory. Broken links and directory
symlinks stop the run with exit 3.

A CSV uses its filename stem as the object ID. For `A.csv`, `A.oem` or
a single-segment `A.ocm` without embedded covariance, put any [separate
covariance series](pair_screen.md#trajectories-and-covariance) in `A_cov.csv`
in the same directory. Use one time convention and one inertial frame
throughout. Each trajectory of the
[same spacecraft](pair_screen.md#spacecraft-identity) is screened against
other spacecraft. Alternatives never screen against each other. CSVs with
the same stem in separate directories count as alternatives. If distinct
spacecraft share a report ID, the run stops with exit 2.

Use the exact file IDs in radius and volume tables. With `--tracss`,
decimal table keys and OCM IDs without a catalog name ignore leading zeros.
If that would give two distinct spacecraft the same table key, the run
stops before screening.

For physical radii, choose one source for the fleet.

| Option | Radius in meters |
| --- | --- |
| `--radius-m` | Same radius for each object. The combined radius is twice this value. |
| `--combined-radius-m` | Same combined radius for every pair. |
| `--radii` | [YAML catalog](pair_screen.md#save-a-configuration) with one radius per admitted ID. |
| `--volumes` | [CSV table](tracss.md#screen-the-ephemerides) with each object's radius and screening half widths. Radii may be blank unless Pc is required. |

With `--volumes`, list every ID admitted to screening. Give each primary
three positive half widths in km. Leave all three blank for a secondary-only
object. Each pair needs at least one primary. An omitted row stops the run
with exit 2. Each half width must cover the combined known radii of the
primary and its largest partner. Omit `--screen-radius-m` for this mode.

The default spherical screen radius is 10 km. Each event is a local minimum
inside the volume. A pair already inside at the window boundary with its minimum
outside the window does not count. For contact anywhere in a time interval,
use `screen`. Optionally set `--start`, `--stop` and `--require-full-coverage`.
By default each pair uses its available overlap. `pairs` counts eligible
file pairs with positive-duration overlap. `no_overlap_pairs` counts
eligible file pairs that share no interval, including those touching at one
epoch. Both counts exclude same-object alternatives and pairs of secondary-only
objects. The run returns exit 4 for zero overlapping pairs, any disjoint pair,
interior gaps, unresolved minima or missing required Pc. Resolved events
remain available.

`clipped` and `outside_window` count trajectories that cover only part
of the request or none of it. Either condition produces exit 4 with
`--require-full-coverage`. `excluded_od_age` counts files rejected by the
[TraCSS age filter](tracss.md#screen-the-ephemerides) before screening.

Set `--independent` only when the object errors can be treated as independent.
With radii and independence specified, use `--compute-pc required` to require
an estimate for every event.

`fleet.json` reports coverage, costs and the first 100 events. Each line of
`results.jsonl` holds a full event with source files, both directional flags,
TCA in TAI or elapsed nanoseconds, miss distance in meters, relative speed
in m/s and Cartesian states in SI. Missing estimates are null.

The [local Pc methods](pair_screen.md#choose-a-pc-method) accept
`--covariance-policy cara` (the default) or `--covariance-policy strict`.
`pc_remediated` counts estimates that used a changed distribution.
For those events, `covariance` reports the projected variances before and
after clipping and the floor in m². The two source matrices remain unchanged.

`covariance_dimensions` and `covariances` follow the order of `ids`.
Each matrix stores the lower triangle by row. Dimension 3 gives six entries
for X, Y, Z in m². Dimension 6 gives 21 entries for X, Y, Z, VX, VY, VZ
in m², m²/s and m²/s². Both fields use null for an object without covariance.
Between samples, velocity terms require a full matrix at both endpoints.
At an exact sample epoch the report retains that sample's dimension.
Older rows without dimensions can contain 15 padding zeros after the six
position entries. Conjkit treats those rows as position only.

`--jobs` limits concurrent search workers to 1–256 (default 1). The CLI stores
compressed trajectory slices in a temporary file and loads one time tile at
a time. `--tile-s` takes an integer from 1 to 86,400 seconds (default 600).
Shorter tiles hold fewer simultaneous arcs but duplicate more boundary samples.

From C++, link `conjkit::study` and include `<conjkit/fleet_minima.hpp>`.
`pair_screen::minima` returns every local minimum of one normalized pair,
including several within one continuous visit. `fleet_minima::search`
does the same for all pairs whose overlap starts in one time tile. Check
`batch.error` and `batch.unresolved` before interpreting an empty batch.
For parallel queries, construct the index with `Search::make` and check
the returned `std::expected`. Keep both the roster and the slices alive
and unchanged throughout the search.

```cpp
const auto index = conjkit::fleet_minima::Search::make(request, roster, slices, tile);
if (!index) return std::unexpected(index.error());
conjkit::fleet_minima::Batch batch;
for (std::size_t i = 0; i < index->size(); ++i) index->query(i, batch);
```

The library starts no threads. `Search` is read-only after construction,
so several threads can call `query` on separate batches. Combine them
with `fleet_minima::merge`, as the command does for `--jobs`.

See [TraCSS comparisons](tracss.md) for the reference CSV workflow.

## Reuse settings

`init` writes `A.oem`, `B.oem`, a pair document and a separate defaults
file. Edit the assumptions before replacing the trajectories. The example
uses independent Gaussian errors and radii of 2 and 3 m.

```yaml
defaults:
  screen_radius_m: 100
  max_gap_s: 10
  primary_radius_m: 2
  secondary_radius_m: 3
  independent: true
  explain: true
screen:
  pc_method: disk
pc:
  method: auto
catalog:
  jobs: 4
  sort: pc
  top: 10
  progress: true
  html: true
```

Use `--config FILE` explicitly. Keys use underscores for option names.
Command-line values take precedence over the command section, followed
by applicable `defaults`. Use `compare-trajectories` for path comparisons
and `benchmark` for `benchmark tracss`. Covariance files, joint factors,
radii and screening volume tables resolve relative to the configuration file.
Supply `--out` and `--open` on the command line. Set `independent` and
`radius_m` in the `fleet` section to apply those options to fleet runs.

A [pair YAML](pair_screen.md#save-a-configuration) owns its trajectories,
screen and physical assumptions. Conjkit lists skipped science settings
on standard error. The time window, `covariance_policy`, `pc` method selection,
sampling controls and presentation settings still apply. For [CDMs](messages.md), assert
independence separately with `--independent` or in the `cdm` or `history`
section. Set `history.max_gap_s` for gaps between issue times.

## Review a catalog

Run this example from the repository root.

```sh
conjkit catalog examples/screen/A.csv --against examples/screen/catalog \
  --primary-covariance examples/screen/A_cov.csv --primary-radius-m 2 \
  --secondary-radius-m 3 --independent --start 0 --stop 10 \
  --require-full-coverage --sort pc --top 10 --jobs 4 --progress \
  --out fleet --open
```

`--start` and `--stop` use UTC for absolute epochs and seconds for
elapsed-time files. Either bound can be omitted. Conjkit reports changes
over the usable common interval and flags clipped requests. Add
`--require-full-coverage` to return exit 4 on clipping and mark affected
comparisons indeterminate. Interior gaps always leave coverage incomplete.
See [time and coverage](geometry_cli.md#select-the-interval).

- `--jobs N` limits catalog workers to 1–256, default 1. CPU usage depends
  on the workload and available cores. `--progress` reports processed members,
  percent complete and an ETA based on average throughput to standard error.
- `--sort pc` puts the largest computed local Pc first. `miss` and `tca`
  use the smallest resolved distance and earliest TCA. These extrema can
  occur on different visits. File name breaks ties and is the default order.
- Use `--review` instead of `--sort` to see unresolved or clipped results
  first, then new encounters and missing requested Pc. `--top N` limits
  terminal output while retaining those unresolved or missing results.
  JSON, CSV and HTML retain every member.
- `--quiet` suppresses routine text and progress. Explicit `--json` still
  writes results to standard output. `--explain` adds assumptions and
  checks for unavailable results. Exit 4 indicates incomplete required work.

From C++, screen each trajectory with `pair_screen::evaluate` and pass both
results to `pair_screen::change`. It reports `introduced`, `removed`,
`inside_both` or `outside_both`, and `indeterminate` unless both screens
are complete.

## Inspect a saved report

Add `--out NEW_DIR --html` to `screen`, `pc`, `catalog`, `compare-trajectories`,
`cdm`, `history`, `fleet` or `benchmark tracss`. Use `--open` in place of
`--html` to launch the system browser after publication. Output directories
must be new. `render` checks the saved files against their checksums and
writes a separate `index.html`. It uses the saved results without reading
the original trajectories. The HTML embeds the data, including object IDs.
Fleet and benchmark reports show a sample of up to 100 rows. Read
`results.jsonl` or `comparison.csv` for the full event list.

Select a catalog row or timeline point to review its visits. Drag the
relative trajectory to rotate it. The slider moves the time cursor on
the radial, transverse and normal (RTN), distance and speed plots.
Playback advances one sample per step. A 240-interval display grid includes
additional visit boundaries and resolved TCAs. The numerical search uses
the original interpolants. Catalog paths without visits omit display samples.

Where a projected covariance is available, the report shows the combined
radius and one-, two- and three-standard-deviation contours on equal axes.
The viewer evaluates disk Pc at 33 covariance multipliers from 1/16 to 16
with the mean and radius fixed. The highest sampled value is a grid
estimate. The [method guide](advanced_pc.md) distinguishes local Pc,
sampled contact over a window and expected inward crossings.
