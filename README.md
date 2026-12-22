<!--
@file README.md
@brief Build Conjkit, screen trajectories and compare local collision probabilities.
@author Watson
-->

# conjkit

Conjkit finds close approaches between satellites and estimates the
collision probability of each one. It is a C++23 library with a
command-line tool on top. It reads trajectories as CSV, OEM or
[OCM](docs/ocm.md) files, and it reads Conjunction Data Messages (CDMs).

It does not propagate orbits. You give it trajectories that already include
any maneuvers, and it works on the stretch of time they have in common.

This is research code, not an operational system. The
[verification](#verification) section says what it has been checked against.

| Command | What it does |
| --- | --- |
| [`inspect`, `closest`](docs/geometry_cli.md) | Checks a trajectory, or finds the minimum separation of two without a threshold. |
| [`screen`](#screen-two-trajectories) | Lists each close approach with its time, miss distance and relative speed. |
| [`pc`](#compare-pc-methods) | Estimates the collision probability (Pc) of an approach, contact over a time window, or the expected number of entries. |
| [`cdm`, `history`](docs/messages.md) | Reviews one CDM, or compares the revisions of one encounter. |
| [`catalog`](#screen-a-catalog) | Screens one object against a directory of trajectories. |
| [`fleet`, `benchmark tracss`](#screen-all-pairs-and-compare-results) | Screens every pair in a fleet and compares the result with a CSieve reference file. |
| [`compare-trajectories`](#compare-trajectories) | Shows which conjunctions a proposed trajectory adds or removes. |

## Build and run

You need CMake 3.23 or newer, a C++23 compiler and zlib. The tests also
need Python 3.9 or newer. CI builds on Ubuntu 24.04 with GCC 13, GCC 14 and
Clang 18, and on macOS 15 with Apple Clang.

From the repository root, in a macOS or Linux shell:

```sh
cmake --preset cli -DCONJKIT_DEPENDENCIES=FETCH
cmake --build --preset cli --target conjkit_cli --parallel 2
export PATH="$PWD/build/presets/cli:$PATH"
conjkit demo --open
```

The last line runs a built-in example and opens its report in a browser.
Leave off `--open` on a machine without one. `conjkit init tracks` writes
example inputs you can edit. The [operator guide](docs/operator.md) covers
time windows, saved settings, parallel catalog runs and offline reports.

The first configure downloads the two parsers the tool uses, yaml-cpp and
RapidJSON, at [pinned revisions](cmake/dependencies/fetch.cmake). To build
without network access,
[use installed copies](docs/study.md#build-the-optional-application).

### Screen two trajectories

```sh
conjkit screen examples/screen/A.csv examples/screen/B.csv \
  --screen-radius-m 100 --compute-pc never
```

The two example objects pass 30 m apart, 5 s after the start, at a relative
speed of 100 m/s. The 100 m radius is a distance between centers.

[Pair inputs](docs/pair_screen.md) describes the CSV columns, frames and
covariance formats for your own data. `--start` and `--stop` limit the
window.

### Compare Pc methods

```sh
conjkit pc examples/screen/A.oem examples/screen/B.oem \
  --screen-radius-m 100 --primary-radius-m 2 --secondary-radius-m 3 \
  --independent --methods foster,elrod,disk,principal_circle
```

The example OEMs carry 6×6 state covariance. With independent errors and a
5 m combined radius, all four methods give Pc ≈ 0.00169977.

These four work in the encounter plane, so they assume the relative motion
is close to a straight line and the covariance barely changes during the
pass. A 3×3 position covariance is enough for them. Foster, Elrod and the
principal circle
[adjust a deficient covariance the way CARA does](docs/pair_screen.md#choose-a-pc-method),
and `--covariance-policy strict` turns that off.

[`--method auto`](docs/advanced_pc.md#local-selection) picks one of them.
`--methods all` adds a Monte Carlo estimate in the plane and the
[expected number of inward crossings](docs/advanced_pc.md#expected-inward-entries).
That count can be greater than one, and by default it needs 6×6 covariance
on both objects. With 3×3 covariance you have to ask for
`--ephemeris-model position-only`, so read its assumptions first.

### Estimate contact over a time window

```sh
conjkit pc examples/screen/trials.yaml --method ensemble \
  --primary-radius-m 2 --secondary-radius-m 3 --explain
```

This reports how many sampled trajectory pairs touch at any time in the
window. In the example, one of the two pairs does.

For that fraction to be a probability, the paths must be
[sampled jointly, or come with a joint error model](docs/advanced_pc.md#contact-over-a-time-window).
A covariance at each epoch is not enough, because it says nothing about how
the errors at different times are related. The optional
[dynamics adapter](adapters/astro/README.md) generates sampled paths from
orbit determination states with Astroforces and Astrointegrator.

### Screen a catalog

```sh
conjkit catalog examples/screen/A.csv --against examples/screen/catalog --compute-pc never
```

Keep the primary's file outside the catalog directory. When the inputs are
files and `--screen-radius-m` is not given, `catalog`,
`compare-trajectories` and the local `pc` methods screen at 1,000 m.

### Screen all pairs and compare results

This example is synthetic, with two OCMs and an analytic reference, and it
runs offline.

```sh
conjkit fleet examples/tracss/tracks --tracss --combined-radius-m 5 \
  --independent --out fleet-run
conjkit benchmark tracss --results fleet-run --reference examples/tracss/synthetic.csv \
  --covariance-units m2 --out comparison --open
```

You should get one match at 30 m with Pc ≈ 0.00169977. The request covers a
week, but the two files share only 8 seconds, and the report counts both as
clipped. [Fleet screening](docs/operator.md#screen-all-pairs) reports local
minima of the distance. The [TraCSS guide](docs/tracss.md) covers the
separate NOAA dataset.

### Compare trajectories

```sh
conjkit compare-trajectories examples/screen/A.csv examples/screen/proposed.csv \
  --against examples/screen/catalog --screen-radius-m 100 --compute-pc never
```

The proposed path is 2 km away from the original. That removes the 30 m
approach to B and adds one to C. Each comparison covers the time that both
versions of the primary and the other object share.

For OEM and OCM files, Conjkit checks that the two versions
[are the same spacecraft](docs/pair_screen.md#spacecraft-identity). It
cannot do that for a CSV, so there you have to be sure yourself.

### Save and review results

`screen`, `pc`, `catalog` and `compare-trajectories` print JSON with
`--json` and save a report with `--out NEW_DIR`. `--html` adds the offline
viewer and `--open` launches it.

Exit code 4 means some of the requested work could not be done, for example
a required Pc that could not be computed or a gap in a trajectory. The
results that were computed are still written, together with the gaps. Check
those before reading an empty event list as no conjunctions.
`--require-full-coverage` makes a window that the trajectories only partly
cover return 4 as well.

## Use the installed package

To use the C++ libraries from your own project, build and install them.
This needs no network access.

```sh
cmake --preset release
cmake --build --preset release --parallel 2
cmake --install build/presets/release --prefix "$PWD/stage"
```

Point `CMAKE_PREFIX_PATH` at the absolute path of `stage/` when you
configure your project. The
[quickstart](examples/quickstart/CMakeLists.txt) is a complete example.

```cmake
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS probability)
target_link_libraries(my_app PRIVATE conjkit::probability)
```

There is one library per domain, and linking one pulls in the ones it
depends on.

| Target | Contents |
| --- | --- |
| `conjkit::probability` | Plane, rate, orbital, sampling and uncertainty methods |
| `conjkit::screening` | Pair and fleet screening, indexing and partitioned work |
| `conjkit::trajectory` | Trajectory normalization on one time grid |
| `conjkit::io` | CDM, OEM, OCM and CSV readers and their adapters to the methods |
| `conjkit::assessment` | Policy, evidence, history and audit |
| `conjkit::study` | Study, pair and fleet services and the method catalog |
| `conjkit::encounter` | Encounter frame and projection |
| `conjkit::digest` | Content digest |
| `conjkit::core` | Shared types and reporting rules: `conjkit::types` and `conjkit::reporting` |

## Guides

The [guide overview](docs/index.md) is the place to start. It explains what
each result means and what each method assumes.

- [C++ examples](examples/README.md): trajectories, Pc, Monte Carlo and catalog screening
- [3D viewer and figures](examples/encounter_view/README.md): CDM and fleet reviews
- [YAML studies](docs/study.md): fixed encounter planes and synthetic campaigns, with `validate`, `run`, `compare`, `assess`, `verify` and `render`
- [Method inventory](docs/method_inventory.md): the callable C++ methods and their external references (`conjkit methods --help`)

## Verification

After configuring as above, build everything and run the tests:

```sh
cmake --build --preset cli --parallel 2
ctest --preset cli
```

How the results compare with other calculations:

- The plane integral (CARA's Pc2D) matches an
  [independent calculation](docs/coverage.md#planar-comparison) to 10⁻¹²
  relative on all 53 CDMs and all 128 synthetic cases.
- It matches the
  [archived NASA CARA workbook](docs/coverage.md#agreement-with-the-cara-workbook)
  on all 53 values to 10⁻⁶ relative, which is the tolerance of CARA's own
  plane integral. The largest relative difference is 1.54 × 10⁻⁸.
- The separate [orbital selector](docs/coverage.md#orbital-comparison)
  agrees with the workbook on all 53 selected values and all 212 threshold
  decisions.

The [verification record](docs/verification.md) has the details, and the
[roadmap](docs/roadmap.md) lists what is still open.

## Citing

If you use Conjkit in published work, please cite it with
[CITATION.cff](CITATION.cff). The [changelog](CHANGELOG.md) lists what
changed in each release.

## License

[BSD 2-Clause](LICENSE). Copyright © 2026 Ryan Watson.
