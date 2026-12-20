<!--
@file README.md
@brief Build, use and validate the standalone C++23 conjunction assessment toolkit.
@author Watson
-->

# conjkit

Conjkit is a standalone C++23 library for satellite conjunction assessment.
It screens trajectories for close approaches, estimates collision probability
(Pc) and compares planned and reconstructed trajectories against the same catalog.

**Ground research only.** Each result applies to the supplied trajectories,
uncertainty model and time window. Conjkit cannot authorize a maneuver.
See [method coverage](docs/coverage.md) for unresolved differences with
NASA CARA and the [roadmap](docs/roadmap.md) for other limits.

## Build and run

Use CMake 3.23 or newer, a C++23 compiler with `std::expected` and IEEE
binary64. The default library builds offline without third-party packages
or external datasets. The [optional CLI](docs/study.md#build-the-optional-application)
can use installed parsers or download pinned sources.

```sh
cmake --preset release
cmake --build --preset release
ctest --preset release
cmake --install build/presets/release --prefix "$PWD/stage"
cmake -S examples/quickstart -B build/quickstart -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build build/quickstart
build/quickstart/quickstart
```

The [quickstart](examples/quickstart/quickstart.cpp) prints a zero miss
distance and Pc = 0.393469340287. The two tracks cross at the input epoch.
Each object has independent isotropic Gaussian position errors with
variance 0.5 m² per axis. For a 1 m combined radius the exact disk
probability is 1 − exp(−1/2).

Use [the installed examples](examples/README.md) to try a CDM, screen a
catalog or compare trajectories with maneuvers already applied.

Use the same [preset](CMakePresets.json) for configure, build and test.
Choose `debug`, `release`, `relwithdebinfo` or `minsizerel` for the library.
`cli` and `validation` add the application or reference drivers to Release.
`asan` and `ubsan` use Clang or GCC with debug symbols. `flight` builds
only the restricted reporting profile.

Each preset uses `build/presets/<name>` and defaults to four build jobs
and two test jobs. Override either limit with `--parallel N`. Set local
compiler and package paths in the ignored `CMakeUserPresets.json`.

## Choose a workflow

| Task | Start here |
| --- | --- |
| Compare supplied trajectories and generate offline HTML or PDF | [YAML study CLI](docs/study.md) · the example removes two visits with B and introduces one with C |
| Explore a CDM, encounter geometry or fleet history | [Interactive viewer and SciencePlots figures](examples/encounter_view/README.md) |
| Compute circular Pc from two states | [Local disk API](examples/quickstart/quickstart.cpp) · [separate projection and quadrature](examples/collision_probability/encounter_pc.cpp) |
| Choose a probability or entry-count method | [Method comparison](docs/methods.md) · [automatic selection](docs/multistep.md) · [adapter inventory](docs/method_inventory.md) |
| Screen a catalog or replay revisions | [Ground replay](docs/ground.md) · [fleet screening](docs/orbital_fleet.md) · [workload measurements](docs/performance.md) |
| Replay reporting rules | [Near-Earth profile and missing evidence](docs/reporting.md) · [bounded build](docs/bounded.md) |

## Use the installed package

Set `CMAKE_PREFIX_PATH` to the installation prefix. Request just the
components your application uses. CMake resolves their dependencies
and rejects missing required components.

```cmake
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS probability)
target_link_libraries(my_app PRIVATE conjkit::probability)
```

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
For a disk integral alone, link `conjkit::pc`. To support both profiles,
request `COMPONENTS core OPTIONAL_COMPONENTS pc` and check `conjkit_pc_FOUND`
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
cmake -S examples -B build/examples -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build build/examples --parallel 2
build/examples/bin/ground_replay examples/synthetic.cdm
build/examples/bin/orbital_study --svg > build/crossings.svg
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
