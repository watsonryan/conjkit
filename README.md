<!--
@file README.md
@brief Build Conjkit, screen trajectories and compare local collision probabilities.
@author Watson
-->

# conjkit

Conjkit is a standalone C++23 library and command-line tool for satellite
conjunction assessment. It reads CSV time series, Orbit Ephemeris Messages
(OEMs), [Orbit Comprehensive Messages](docs/ocm.md) (OCMs) and Conjunction
Data Messages (CDMs).

Supply each trajectory with maneuvers already applied. Within each file,
state epochs must increase strictly across all segments. Conjkit screens
the interpolated paths over their shared interval.

| Command | Use it to |
| --- | --- |
| [`inspect`, `closest`](docs/geometry_cli.md) | Check a trajectory or find the minimum separation without choosing a threshold. |
| [`screen`](#screen-two-trajectories) | Find the time, miss distance and relative speed of each close approach. |
| [`pc`](#compare-pc-methods) | Estimate local collision probability (Pc), contact over a time window or expected entries. |
| [`cdm`, `history`](docs/messages.md) | Review a provider message or compare revisions of one encounter. |
| [`catalog`](#screen-a-catalog) | Screen one object against a directory of trajectories. |
| [`fleet`, `benchmark tracss`](#screen-all-pairs-and-compare-results) | Find local minima across a fleet and compare them with a CSieve reference file. |
| [`compare-trajectories`](#compare-trajectories) | Identify conjunctions a proposed trajectory adds or removes. |

## Build and run

Use CMake 3.23+, a C++23 toolchain with `std::expected` and IEEE binary64,
system zlib headers and Python 3.9+ for tests. Run these commands from the
repository root in a macOS or Linux shell.

```sh
cmake --preset cli -DCONJKIT_DEPENDENCIES=FETCH
cmake --build --preset cli --target conjkit_cli --parallel 2
export PATH="$PWD/build/presets/cli:$PATH"
conjkit demo --open
```

The demo opens a self-contained report. Omit `--open` on a server.
Run `conjkit init tracks` for editable inputs. See the [operator guide](docs/operator.md)
for time windows, reusable settings, parallel catalogs and offline reports.

The first configuration downloads [pinned parser sources](cmake/dependencies/fetch.cmake).
For an offline build, use [installed parsers](docs/study.md#build-the-optional-application).

### Screen two trajectories

```sh
conjkit screen examples/screen/A.csv examples/screen/B.csv \
  --screen-radius-m 100 --compute-pc never
```

The objects pass **30 m apart at 5 s** with a relative speed of 100 m/s.
The 100 m threshold applies to the distance between their centers. For your
own data, see the [CSV columns, frames and covariance formats](docs/pair_screen.md).
Use `--start` and `--stop` to request a window. Add `--require-full-coverage`
to make a clipped window return exit code 4.

### Compare Pc methods

```sh
conjkit pc examples/screen/A.oem examples/screen/B.oem \
  --screen-radius-m 100 --primary-radius-m 2 --secondary-radius-m 3 \
  --independent --methods foster,elrod,disk,principal_circle
```

The OEMs include 6×6 state covariance. With independent Gaussian errors and a 5 m
combined radius, all four methods give **Pc ≈ 0.00169977** for this visit.
Use local 2D Pc when relative motion is nearly straight and covariance
changes negligibly during the encounter. A 3×3 position covariance also
suffices for local Pc. Foster, Elrod and principal circle apply their own
[CARA covariance rules](docs/pair_screen.md#choose-a-pc-method).
Use `--covariance-policy strict` to disable clipping.

[`--method auto`](docs/advanced_pc.md#local-selection) selects a local integral.
`--methods all` adds projected Monte Carlo and the [expected number of inward
crossings](docs/advanced_pc.md#expected-inward-entries) to the four integrals.
The count can exceed one. It requires 6×6 covariance on both paths by default.
For two 3×3 inputs, review the assumptions of `--ephemeris-model position-only`
before selecting it.

### Estimate contact over a time window

```sh
conjkit pc examples/screen/trials.yaml --method ensemble \
  --primary-radius-m 2 --secondary-radius-m 3 --explain
```

One of these two example trajectory pairs makes contact. For a probability
estimate, supply [jointly sampled paths or a joint trajectory error model](docs/advanced_pc.md#contact-over-a-time-window).
Per-epoch covariance alone leaves the dependence between epochs unknown.
The optional [C++ dynamics adapter](adapters/astro/README.md) generates paths
in memory from orbit determination states using Astroforces and Astrointegrator.

### Screen a catalog

```sh
conjkit catalog examples/screen/A.csv --against examples/screen/catalog --compute-pc never
```

Keep the primary outside the catalog directory. For direct file inputs, `catalog`,
`compare-trajectories` and local `pc` methods default to a 1,000 m screen. Set
`--screen-radius-m` to change it.

### Screen all pairs and compare results

This synthetic example uses two OCMs and an analytic reference. It runs offline.

```sh
conjkit fleet examples/tracss/tracks --tracss --combined-radius-m 5 \
  --independent --out fleet-run
conjkit benchmark tracss --results fleet-run --reference examples/tracss/synthetic.csv \
  --covariance-units m2 --out comparison --open
```

Expect one match at 30 m with Pc ≈ 0.00169977. Both files are clipped
to **8 seconds of shared coverage** within the requested week.
[Fleet screening](docs/operator.md#screen-all-pairs) reports local minima.
The [TraCSS guide](docs/tracss.md) covers the separate NOAA dataset.

### Compare trajectories

```sh
conjkit compare-trajectories examples/screen/A.csv examples/screen/proposed.csv \
  --against examples/screen/catalog --screen-radius-m 100 --compute-pc never
```

The proposed path is offset by 2 km, removing a 30 m approach to B and introducing one to C.
Each comparison uses the time interval shared by both paths and the secondary.
Conjkit checks that both primary ephemerides [identify the same spacecraft](docs/pair_screen.md#spacecraft-identity).
If either path is a CSV, you make that determination.

### Save and review results

For `screen`, `pc`, `catalog` and `compare-trajectories`, use `--json` for
standard output or `--out NEW_DIR` to save a report. Add `--html` for the
offline viewer or `--open` to launch it. **Exit code 4 means required work
is incomplete.** Inspect the retained results and coverage gaps before
interpreting an empty event list.

## Use the installed package

Build the C++ libraries offline and install them in `stage/`.

```sh
cmake --preset release
cmake --build --preset release --parallel 2
cmake --install build/presets/release --prefix "$PWD/stage"
```

Set `CMAKE_PREFIX_PATH` to the absolute path of `stage/` when configuring
your project. To link the probability library to an existing target,
follow the [quickstart](examples/quickstart/CMakeLists.txt).

```cmake
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS probability)
target_link_libraries(my_app PRIVATE conjkit::probability)
```

Link the domains your application uses directly. See the [C++ architecture guide](docs/architecture.md)
for the dependency graph, migration notes and narrower study headers.

| Target | Contents |
| --- | --- |
| `conjkit::probability` | Plane, rate, orbital, sampling and uncertainty methods |
| `conjkit::geometry` | Linear and bounded screening, normalized orbital fleets, indices and shards |
| `conjkit::decoders` | Message and CSV readers, transport and trajectory normalization adapters |
| `conjkit::provenance` | Run manifests and dependency tracking |
| `conjkit::screening` | Geometry plus OEM screening, time tiles and orbital rescreening |
| `conjkit::trajectory` | Trajectory normalization on one time grid |
| `conjkit::io` | CDM, OEM, OCM and CSV readers and their adapters to the methods |
| `conjkit::assessment` | Policy, evidence, history and audit |
| `conjkit::study` | Study, pair and fleet services and the method catalog |
| `conjkit::astro` | [Optional trajectory adapter](adapters/astro/README.md) for Astroforces and Astrointegrator |
| `conjkit::encounter` | Encounter frame and projection |
| `conjkit::digest` | Content digest |
| `conjkit::core` | Shared types and reporting rules: `conjkit::types` and `conjkit::reporting` |

## Guides

Start with the [guide overview](docs/index.md) for what each result means,
what each method assumes and the shared conventions.

- [C++ examples](examples/README.md) for trajectories, Pc, Monte Carlo and catalog screening
- [3D viewer and figures](examples/encounter_view/README.md) for Conjunction Data Messages (CDMs) and fleet reviews
- [YAML studies](docs/study.md) for fixed encounter planes and synthetic campaigns using `validate`, `run`, `compare`, `assess`, `verify` and `render`
- [Method inventory](docs/method_inventory.md) with callable C++ methods and external references (`conjkit methods --help`)

## Verification

After configuring the CLI, build the test targets and run the suite.

```sh
cmake --build --preset cli --parallel 2
ctest --preset cli
```

At 10⁻¹² relative tolerance, forced Pc2D agrees with the [independent
calculation](docs/coverage.md#planar-comparison) on 53/53 CDMs and 128/128
synthetic cases. It [agrees with the archived NASA CARA workbook](docs/coverage.md#agreement-with-the-cara-workbook)
on 53/53 values at 10⁻⁶ relative, the tolerance of CARA's own plane
integral. The largest relative difference is 1.54 × 10⁻⁸. The separate
[orbital selector](docs/coverage.md#orbital-comparison) agrees with the
workbook on 53/53 selected values and 212/212 threshold decisions. See the
[verification record](docs/verification.md) and [open issues](docs/roadmap.md).

## Cite and track changes

Cite Conjkit with the metadata in [CITATION.cff](CITATION.cff). The
[changelog](CHANGELOG.md) lists what changed in each release.

## License

[BSD 2-Clause](LICENSE) · Copyright © 2026 Ryan Watson. Retain the copyright
notice, conditions and disclaimer when redistributing. No warranty is provided.
