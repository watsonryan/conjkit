<!--
@file README.md
@brief Build, use and validate the standalone C++23 conjunction assessment toolkit.
@author Watson
-->

# conjkit

Conjkit is a standalone C++23 library for satellite conjunction assessment
with an optional command-line tool. It screens trajectories for close approaches,
estimates collision probability (Pc) and compares planned and reconstructed
trajectories against the same catalog.

[Screen two trajectories](#screen-two-trajectories) · [Compare Pc methods](#compare-pc-methods) · [Screen a catalog](#screen-a-catalog) · [Run the examples](#run-the-c-examples) · [Read a CDM](#read-a-cdm) · [Run a YAML study](#run-a-yaml-study) · [Use Conjkit in C++](#use-the-installed-package)

**Ground research only.** Each result applies to the supplied trajectories,
uncertainty model and time window. Conjkit cannot authorize a maneuver.
See [method coverage](docs/coverage.md) for unresolved differences with
NASA CARA and the [roadmap](docs/roadmap.md) for other limits.

## Build and run

Use CMake 3.23 or newer and a C++23 toolchain with `std::expected` and
IEEE binary64. These commands use a macOS or Linux shell and a
single-configuration generator such as Unix Makefiles or Ninja.

```sh
git clone https://github.com/watsonryan/conjkit.git
cd conjkit
```

Run the remaining commands from this directory. The CLI and the
[offline C++ examples](#run-the-c-examples) build independently.

## Screen two trajectories

From the [repository root](#build-and-run), build the `conjkit` executable
with the `cli` preset. It requires Python 3.9 or newer for tests and
sample generation. On the first run, CMake downloads
[pinned yaml-cpp and RapidJSON sources](cmake/dependencies/fetch.cmake).
For installed parsers, see [offline setup](docs/study.md#build-the-optional-application).

```sh
cmake --preset cli -DCONJKIT_DEPENDENCIES=FETCH
cmake --build --preset cli --target conjkit_cli --parallel 2
cli=build/presets/cli/conjkit
"$cli" --help
```

Screen two [OEM files](examples/screen) for approaches within 100 m.
The objects have radii of 2 m and 3 m. This example uses their embedded
covariances, assumes independent errors and selects the Elrod disk method.

```sh
"$cli" screen examples/screen/A.oem examples/screen/B.oem \
  --primary-radius-m 2 --secondary-radius-m 3 --screen-radius-m 100 \
  --independent --pc-method elrod
```

Closest approach occurs at 00:00:05 UTC on January 1, 2025. The centers
pass 30 m apart at 100 m/s. That leaves 25 m between the nominal spherical
surfaces. The local collision probability is approximately 0.00169977.

For two position or state time series, the first command below screens
geometry alone. The second reads [a pair configuration](examples/screen/encounter.yaml)
and writes `screen.json`, `encounters.csv`, `range.svg` and checksums in a new directory.

```sh
"$cli" screen examples/screen/A.csv examples/screen/B.csv --screen-radius-m 100
work=$(mktemp -d)
"$cli" screen examples/screen/encounter.yaml --out "$work/encounter"
echo "$work/encounter/range.svg"
```

The [pair screening guide](docs/pair_screen.md) covers file formats, separate
covariance series, method selection, incomplete coverage and SP3/SPK conversion.

## Compare Pc methods

Use `pc` to run several local 2D methods on the same encounter plane.
This [pair file](examples/screen/encounter.yaml) supplies the radii,
screening distance, OEM paths and independent-error assumption.

```sh
"$cli" pc examples/screen/encounter.yaml --methods foster,elrod,disk
```

For this encounter, all three methods give Pc ≈ 0.00169977. With two
trajectory files, supply the physical radii and confirm independence
explicitly. See [Pc inputs and results](docs/pair_screen.md#compare-local-pc-methods).

## Screen a catalog

Put the secondary trajectories in one directory. Run `catalog` for a
single primary or `compare-trajectories` for two versions of the same
primary with any maneuvers already applied.

```sh
tracks=examples/screen
"$cli" catalog "$tracks/A.csv" --against "$tracks/catalog"
"$cli" compare-trajectories "$tracks/A.csv" "$tracks/proposed.csv" \
  --against "$tracks/catalog" --screen-radius-m 100 \
  --primary-radius-m 2 --secondary-radius-m 3 --independent \
  --primary-covariance "$tracks/A_cov.csv" --proposed-covariance "$tracks/A_cov.csv"
```

The synthetic proposed path shifts A by 2 km. The 30 m approach to B
disappears and a 30 m approach to C appears. Both occur at 5 s in
their respective scenarios. This example uses the same position
covariance for both versions of A.

The direct commands `catalog`, `compare-trajectories` and `pc` default
to a 1,000 m screening radius for file arguments. Use `--screen-radius-m`
to set your own threshold. Add `--json` for machine-readable results
or `--out NEW_DIR` to save reports. See [catalog files, individual
radii and coverage](docs/pair_screen.md#screen-a-directory).

## Run the C++ examples

The default build produces libraries and tests. Install the libraries
locally in `stage/` and build the example programs against them. This
works offline with the included data.

```sh
cmake --preset release
cmake --build --preset release --parallel 3
cmake --install build/presets/release --prefix "$PWD/stage"
cmake -S examples -B build/examples -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build build/examples --parallel 3
build/examples/bin/quickstart
```

Expected [quickstart](examples/quickstart/quickstart.cpp) output

```text
Miss (m) = 0
Pc = 0.393469340287
```

The tracks cross at the input epoch. Each object has independent isotropic
Gaussian position errors with variance 0.5 m² per axis. For a 1 m combined
radius the exact disk probability is 1 − exp(−1/2).

| Try another [example](examples/README.md) | Command | What to check |
| --- | --- | --- |
| Assess a synthetic Conjunction Data Message (CDM) | `build/examples/bin/conjunction examples/synthetic.cdm` | Miss distance 137 m, reported Pc 10⁻⁴, disk Pc ≈ 7.34 × 10⁻⁵ |
| Screen a catalog | `build/examples/bin/fleet_study` | Both alternatives introduce an encounter with object 3 at 8 s |
| Compare supplied trajectories | `build/examples/bin/maneuver_comparison` | Two A–B visits disappear and one A–C visit appears |
| Estimate Pc with Monte Carlo sampling | `build/examples/bin/monte_carlo` | The 95% interval contains the exact Pc |
| Plot the inward crossing rate | `build/examples/bin/orbital_study --svg > build/crossings.svg` | Open `build/crossings.svg` in a browser |

## Read a CDM

The `conjunction` example checks results specific to the bundled message.
For your own CDM, build the [JSON exporter](examples/encounter_view.cpp)
against the [library installed in `stage/`](#run-the-c-examples). It
reads one key-value notation (KVN) message from standard input.

```sh
cmake -S examples/encounter_view -B build/view -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build build/view --target encounter_view --parallel 2
build/view/encounter_view --independent --tai-minus-utc 37 --radius-m 30 \
  < examples/synthetic.cdm > build/encounter.json
```

In `build/encounter.json`, expect `status` to be `present`, `miss_m` to be
137 and `pc` to be about 7.34 × 10⁻⁵. The sample assumes independent
errors, TAI − UTC of 37 s at closest approach and a 30 m combined
hard-body radius.

When replacing the input file, set the error model, time offset and
radius for that encounter. Omit `--radius-m` to use the message's radius
if present. See the [viewer guide](examples/encounter_view/README.md) for
input requirements, a 3D view and SciencePlots figures.

## Run a YAML study

[Build the CLI](#screen-two-trajectories) and set `cli=build/presets/cli/conjkit`.
Generate a synthetic catalog, compare two trajectories, check the saved
results against the sample reference and render an offline HTML report.
Run these commands in the same shell. Each run and report needs a new
output directory.

```sh
work=$(mktemp -d)
python3 -B tests/study/fixtures/build_cases.py --out "$work/cases"
"$cli" validate "$work/cases/transfer.yaml" --json
"$cli" run "$work/cases/transfer.yaml" --out "$work/run"
"$cli" verify "$work/run" --reference "$work/cases/transfer.reference.json" --json
"$cli" render "$work/run" --out "$work/report"
echo "$work/report/index.html"
```

The sample run reports `"complete":true` and `"rows":7`. Verification
reports `"passed":true`. Open the printed path in a browser. On macOS,
run `open "$work/report/index.html"`.

In the 4 ms window, `burn_A` removes two A–B visits and introduces one
A–C visit within the 5 m screening radius. The [expected entry count](docs/study.md)
counts each inward crossing of the 1 m hard-body sphere. Pc measures
the probability of at least one collision.

The [v1 study schema](schemas/study-v1.schema.json) supports fixed
encounter planes and synthetic campaigns. Use [the trajectory commands](#screen-a-catalog)
for your own CSV or OEM files. Only directories written by `run` are
inputs to `compare`, `assess`, `verify` and `render`.

## Choose a workflow

| Task | Start here |
| --- | --- |
| Compare supplied trajectories and generate offline HTML or PDF | [YAML studies](docs/study.md) · [Study figures](examples/encounter_view/README.md#plot-a-saved-v1-study) |
| Explore a CDM, encounter geometry or fleet history | [Interactive viewer and SciencePlots figures](examples/encounter_view/README.md) |
| Compute circular Pc from two states | [Local disk API](examples/quickstart/quickstart.cpp) · [separate projection and quadrature](examples/collision_probability/encounter_pc.cpp) |
| Choose a probability or entry-count method | [Method comparison](docs/methods.md) · [automatic selection](docs/multistep.md) · [adapter inventory](docs/method_inventory.md) |
| Screen a catalog or replay revisions | [Ground replay](docs/ground.md) · [fleet screening](docs/orbital_fleet.md) · [workload measurements](docs/performance.md) |
| Replay reporting rules | [Near-Earth profile and missing evidence](docs/reporting.md) · [bounded build](docs/bounded.md) |

## Use the installed package

After [installing Conjkit](#run-the-c-examples), create `my_app/` in the
repository root. This example uses the projected mean (m) and covariance
(m²) from [the sample CDM](#read-a-cdm) and a 30 m combined radius.
Save it as `my_app/main.cpp`.

```cpp
#include <conjkit/pc.hpp>
#include <iostream>

int main() {
    const conjkit::pc::Plane plane{
        .mean_m = {0, -137}, .xx_m2 = 961, .xy_m2 = 0, .yy_m2 = 900};
    const auto result = conjkit::pc::disk(plane, 30.0);
    if (!result) {
        std::cerr << conjkit::pc::error_name(result.error()) << '\n';
        return 1;
    }
    std::cout << result->probability << '\n';
}
```

Save this as `my_app/CMakeLists.txt`.

```cmake
cmake_minimum_required(VERSION 3.23)
project(my_app LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS pc)
add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE conjkit::pc)
```

From the Conjkit root, build against `stage/` and check for `7.33833e-05`.

```sh
cmake -S my_app -B build/my_app -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build build/my_app
build/my_app/my_app
```

If your inputs are two states and covariances, use
[`conjkit::probability`](examples/quickstart/quickstart.cpp) to project
them into the encounter plane. Request the components your application
uses. CMake resolves their dependencies and rejects missing required components.

| Component | Use |
| --- | --- |
| `core` | Checked types and reporting in both the host and restricted builds |
| `trajectory` | [Native SI states with TAI epochs](docs/trajectory.md#native-trajectories) and Cartesian covariances |
| `oem_trajectory` | [OEM and mixed catalogs](docs/trajectory.md#oem-and-mixed-inputs) with a pinned UTC offset table |
| `screening` | Contact geometry, fleet scans and screening after a trajectory change |
| `probability` | Plane, orbital, sampling and entry-rate methods |
| `study` | [Reproducible comparisons](docs/study.md) with buffered or streamed results |
| `io` | [CDM and OEM readers](io/README.md), time conversion and covariance transport |

Each [domain](cmake/domains.cmake) also exposes individual libraries.
To support both the host and restricted builds, request
`COMPONENTS core OPTIONAL_COMPONENTS pc` and check `conjkit_pc_FOUND`
before linking `conjkit::pc`.

The [study service](study/execution.cpp) accepts a prepared C++ study
and sends results to a [writer](study/include/conjkit/study.hpp). The
[CLI](apps/conjkit/main.cpp) connects the [YAML reader](io/case_io/read.cpp),
[run directory writer](io/case_io/write.cpp) and [reports](apps/conjkit/reports.cpp).
C++ clients can supply their own inputs and writer without linking either parser.

The [core](core/include/conjkit), [trajectory](trajectory), [probability](probability),
[screening](screening), [assessment](assessment) and [study](study) directories
own their public headers and implementations. [I/O](io) adapts external
formats. With `BUILD_TESTING=ON`, CMake checks the [dependency rules](cmake/check_domains.cmake)
for every installed target during configuration. CI runs this check for
both build profiles.

## Upgrading to 0.4

CMake accepts compatible patch releases in the requested minor series.
During 0.x, a minor version can change the C++ API. Rebuild clients
after upgrading. Conjkit provides no binary compatibility guarantee.

- Supply one trajectory with `study::Product::from_native` or `from_oem`
  and a [metadata record](docs/trajectory.md#native-trajectories). Both
  return a checked result.
- Replace `row.value` with [`row.measurement()`](docs/evidence.md#typed-probability-records).
  Use `row.status()` and `row.quantity()` to inspect unavailable results.
  The saved study format remains v1.
- Use [`probability::disk`](probability/include/conjkit/probability.hpp)
  for a local encounter with an explicit combined radius, dependence
  model and validity limits. The separate projection and integration
  functions remain available.

<details>
<summary>Component and example directory</summary>

```sh
build/examples/bin/ground_replay examples/synthetic.cdm
build/examples/bin/rate_study --csv > build/rates.csv
build/examples/bin/replay_study --stress
```

| Task | CMake targets in the `conjkit::` namespace | Guide |
| --- | --- | --- |
| Replay near-Earth reporting rules | `types`, `reporting` | [Contracts](docs/reporting.md) and [example](examples/replay.cpp) |
| Read CDM 1.0 and Orbit Ephemeris Message (OEM) 2.0 subsets | `io` | [KVN, restricted XML and 6×6 covariance transport](io/README.md) |
| Transform covariances and prepare a common inertial encounter | `encounter`, `analysis` | [Conventions and assumptions](docs/geometry.md) |
| Compute Pc, ellipse orientation, radial, transverse and normal (RTN) deviations and condition numbers | `diagnostics` | [Conjunction geometry](docs/pc.md#conjunction-diagnostics) |
| Screen fixed-axis volumes along supplied trajectories | `screen`, `refine`, `ephemeris` | [Linear motion](docs/screen.md), [cubics](docs/refine.md), [OEM pairs](docs/ephemeris.md) |
| Search one primary or all pairs | `fleet`, `index` | [Exhaustive coverage](docs/geometry.md#fleet-coverage) and [spatial index](docs/index.md) |
| Compare encounter-plane probabilities | `pc`, `elrod`, `foster`, `methods` | [Principal-axis regions](docs/pc.md), [Elrod](docs/elrod.md), [miss-aligned regions](docs/foster.md), [ordered studies](docs/methods.md) |
| Study uncertainty | `sampling`, `scaling` | [Fixed trial counts](docs/sampling.md) and [covariance scaling](docs/scaling.md) |
| Associate updates and prioritize review | `history`, `assessment` | [Receipt cutoffs](docs/history.md) and [review policy](docs/geometry.md#review-deadlines) |
| Check supplied candidate trajectories against every secondary | `rescreen` | [Nominal, candidate and dispersion comparisons](docs/rescreen.md) |
| Track time-varying volumes and impulses | `schedule` | [Orientation, slab ownership and gaps](docs/schedule.md) |
| Study density correlations, maxima and dilution | `uncertainty` | [Sensitivity inputs and scale searches](docs/uncertainty.md) |
| Calculate expected entries over time | `rates`, `hall`, `ephemeris_pc` | [Gaussian rates](docs/rates.md), [Hall orbital methods](docs/hall.md) and [sampled trajectories](docs/ephemeris_pc.md) |
| Measure geometric credibility | `credibility` | [Disk, sphere and sampled extrema](docs/credibility.md) |
| Run or ingest Monte Carlo trials | `orbital_sampling`, `sdmc`, `simulation`, `bfmc` | [Kepler](docs/orbital_sampling.md), [simple dynamics](docs/sdmc.md), [perturbed propagation](docs/simulation.md) and [external records](docs/bfmc.md) |
| Select methods conditionally | `multistep`, `sequence` | [Orbital study](docs/multistep.md) and [attempts, proxies, fallback and adoption](docs/sequence.md) |
| Verify distributed fleet results | `digest`, `manifest`, `shards` | [Run inventories](docs/evidence.md) and [partition checks](docs/shards.md) |
| Verify bounded orbital workers and alternatives | `orbital_shards`, `orbital_rescreen` | [Bounded workers](docs/orbital_shards.md) and [re-screening](docs/orbital_rescreen.md) |
| Review an encounter across a protected catalog | `ground` | [Inputs, independent labels and limitations](docs/ground.md) |
| Re-screen burn variations and audit review evidence | `dispersion`, `audit` | [Timing and velocity errors](docs/dispersion.md) and [cutoff replay](docs/evidence.md) |

</details>

## Verification

After [building the library and examples](#build-and-run), run both test suites.

```sh
ctest --preset release
ctest --test-dir build/examples --output-on-failure
```

Use the same [preset](CMakePresets.json) for configure, build and test.
Choose `debug`, `release`, `relwithdebinfo` or `minsizerel` for the library.
`cli` and `validation` add the application or reference drivers to Release.
`asan` and `ubsan` use Clang or GCC with debug symbols. `flight` builds
only the restricted reporting profile.

Each preset uses `build/presets/<name>` and defaults to four build jobs
and two test jobs. Override either limit with `--parallel N`. Set local
compiler and package paths in the ignored `CMakeUserPresets.json`.

Generate a [numerical report](validation/README.md#portable-numerical-report)
with a C++23 compiler and Python 3.9 or later. No external data is needed.

```sh
cmake --preset validation
cmake --build --preset validation --target conjkit_verify_portable
```

[Build and test instructions](docs/verification.md) cover sanitizers, the
installed package and the optional [reference comparisons](validation/README.md).
The [independent disk integral](docs/coverage.md#planar-comparison) agrees
with Conjkit at 10⁻¹² relative tolerance on all 53 reference CDMs and 128
synthetic encounters. Against the archived CARA workbook, only 3 of the
53 forced Pc2D results meet that tolerance. The [numerical analysis](docs/verification.md#high-precision-diagnostics)
examines differences in state projection and integration. The
[case ledger](docs/verification/141560e.md#r13--evidence-by-acceptance-case)
records each acceptance result.

Run `doxygen Doxyfile` to generate `build/doxygen/html/index.html`.

## License

Copyright (c) 2026 Ryan Watson. The [BSD 2-Clause License](LICENSE)
allows use, modification and redistribution, including in commercial
and closed-source products.

Keep the copyright notice, both conditions and the disclaimer in source
redistributions. For binaries, include them in the documentation or
other materials supplied with the distribution. The software comes
without warranty.
