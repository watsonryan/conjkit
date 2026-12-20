<!-- @file README.md
@brief Build each C++ example against an installed Conjkit package and check its results.
@author Watson -->
# Installed C++ examples

[Install Conjkit](../README.md#use-the-installed-package) into `stage`. Each directory
in the table is a standalone CMake project. To build one, replace
`examples` in the configure command with its directory, for example
`examples/monte_carlo`. The combined build places executables in
`build/examples/bin` on single-configuration generators.

```sh
cmake -S examples -B build/examples -DCMAKE_PREFIX_PATH="$PWD/stage" -DCMAKE_BUILD_TYPE=Release
cmake --build build/examples --parallel 2
ctest --test-dir build/examples --output-on-failure
```

| Project | Expected result on synthetic inputs |
| --- | --- |
| [Quickstart](quickstart/quickstart.cpp) | Two simultaneous states with independent isotropic errors give zero miss and Pc ≈ 0.393469. |
| [Collision probability](collision_probability/encounter_pc.cpp) | Project RTN covariance and integrate an elongated Gaussian. Pc ≈ 2.92374 × 10⁻⁷ for a 1 m disk. |
| [Native trajectories](native_trajectories/trajectory.cpp) | Interpolate SI samples with separate covariance knots. The x position at the TAI epoch is 0 m. |
| [CDM assessment](cdm_assessment/conjunction.cpp) | Read [synthetic.cdm](synthetic.cdm). At 137 m miss the provider reports 10⁻⁴. The 30 m disk gives 7.34 × 10⁻⁵ and its circumscribed square gives 1.21 × 10⁻⁴. |
| [Catalog screening](catalog_screening/fleet_study.cpp) | Both replacements introduce an encounter with object 3 at 8 s. |
| [Trajectory comparison](trajectory_comparison/trajectory_comparison.cpp) | A supplied replacement removes two A–B visits and introduces one A–C visit. [Expected entries and Pc differ](../docs/study.md). |
| [Monte Carlo](monte_carlo/monte_carlo.cpp) | The fixed sample gives 3,273 hits in 8,192 trials. Its central 95% interval contains the exact disk mass. |
| [Visualization](visualization/orbital_study.cpp) | The coincident circular-orbit example gives Pc ≈ 0.117503. Use `--svg` for the inward rate over time. |

```sh
build/examples/bin/conjunction examples/synthetic.cdm
build/examples/bin/trajectory_comparison
build/examples/bin/ground_replay examples/synthetic.cdm
build/examples/bin/orbital_study --svg > build/crossings.svg
```

The CDM calculation assumes independent errors and unit covariance
multipliers. The disk estimate is below the 10⁻⁴ planning threshold.
A separate emergency notification still triggers review.

The [ground replay](../docs/ground.md) checks the CDM against the catalog
and independent evidence. The low and high cases are ready for review.
The ambiguous case needs more evidence.

For [trajectory files](../docs/pair_screen.md), the CLI examples include
[two paired scenarios](screen/trials.yaml) for `ensemble` and
[one shared Gaussian factor](screen/modes.yaml) for `trajectory_mc`.
Both [window methods](../docs/advanced_pc.md#contact-over-a-time-window)
screen the supplied paths with all maneuver effects already included.

For interactive reports and SciencePlots figures, use the
[encounter viewer](encounter_view/README.md).
