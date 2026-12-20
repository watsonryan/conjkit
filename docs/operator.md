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
Git revision when available at configuration, compiler and SHA-256 of the
readable executable on macOS and Linux.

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
by applicable `defaults`. Use `compare-trajectories` as the section name
for path comparisons. Covariance and radii files resolve relative to the
configuration file. Supply `--out` and `--open` on the command line.

A [pair YAML](pair_screen.md#save-a-configuration) owns its trajectories,
screen and physical assumptions. Conjkit lists skipped science settings
on standard error. The time window, `pc` method selection, sampling controls
and presentation settings still apply. For [CDMs](messages.md), assert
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

## Inspect a saved report

Add `--out NEW_DIR --html` to `screen`, `pc`, `catalog`,
`compare-trajectories`, `cdm` or `history`. Use `--open` in place of
`--html` to launch the system browser after publication. Output directories
must be new. `render` checks the saved files against their checksums and
writes a separate `index.html`. It uses the saved results without reading
the original trajectories. The HTML embeds the data, including object IDs.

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
