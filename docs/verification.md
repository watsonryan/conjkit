<!--
@file verification.md
@brief Reproduce the offline builds, installed consumers and separate numerical experiments.
@author Watson
-->

# Verification record

The [test inventory](test_inventory.md) lists every test the CLI preset
registers. It is generated from the build, and `cli.test_inventory` fails
when the list and the build differ. On macOS arm64 with Apple Clang 17 and
the numerical code at `07a857b`, every test in the inventory passed under
the CLI preset and the library tests passed under the release preset.
The [installed examples](../examples/README.md) and the installed consumer
also passed. With the [viewer tests](../examples/encounter_view/README.md)
at `6712129`, 63/63 passed. These runs used synthetic trajectories and local
fixtures. They did not repeat the external numerical studies below.

The earlier 141560e campaign passed 56 of its 58 [named regressions](verification/141560e.md#r13--evidence-by-acceptance-case).
Its trial generation and scheduling results are historical. The current
workflow [compares supplied trajectories](study.md).
The [two failures](verification/141560e.md#r11--external-comparisons-and-fixed-trials)
concern external numerical agreement and exclusion of the archived
Monte Carlo estimate from the row 45 interval. Rows 41 and 42 lack
complete samples.

| Scope | Evidence |
| --- | --- |
| Reproducible numerical checks | [Synthetic region and cross-build reports](../validation/README.md#portable-numerical-report) and [bounded row 45 study](../validation/rare_event.md) |
| Ground review | [Original failures](verification/ground_review.md#failure-to-test-map) and [follow-up tests](verification/141560e.md#integrated-rerun) |
| Workbook and independent calculation | [Method coverage](coverage.md), [stage differences](#ground-review-comparisons) and [high-precision diagnostics](#high-precision-diagnostics) |
| Installed CLI | [52 eligible CARA estimates and one slow encounter](../validation/README.md#replay-the-public-cara-files). [Synthetic fleet and OCM comparison](tracss.md#check-the-workflow-offline) passed. Official TraCSS comparison pending. |
| CARA method selection | [Octave replay](#full-octave-comparison) and [correlated 3D results](#correlated-3d-counts) |
| Incomplete sampling study | [Original counts and precision](coverage.md#monte-carlo-precision) and [checkpoint audit](../validation/cohort_audit.md) |

## Reproduction

Start with the [offline C++ build](../README.md#use-the-installed-package).
The [CI workflow](../.github/workflows/ci.yml) gives the compiler flags
and exact test commands for Linux, macOS, sanitizers and the restricted
build. Use a fresh build directory per configuration. Match the compiler,
standard library, exception and RTTI settings across library and consumer.

Compile code that includes Conjkit headers with strict floating-point
arithmetic. Use `-fno-fast-math -ffp-contract=off` with GCC or Clang and
`/fp:strict` with MSVC. The installed targets leave these flags to the
consumer. The `constexpr` probability and distance factories in
`<conjkit/units.hpp>` reject nonfinite inputs at the call site, so this
header diagnoses fast-math and finite-only compiler modes. The covariance
checks `pc::valid_floor` and `pc::valid_policy` run in the compiled
`conjkit::probability` library. The [installed consumer](../tests/consumer/fp.cmake)
checks that a translation unit compiled with fast math cannot replace these
checks with versions that accept infinity or NaN.

| CMake option | Effect |
| --- | --- |
| `CONJKIT_BUILD_CLI=ON` | Build the [command-line tools](operator.md) including [YAML studies](study.md#build-the-optional-application) and their process tests |
| `CONJKIT_DEPENDENCIES` | Use installed CLI parsers with `SYSTEM` or pinned downloads with `FETCH` |
| `CONJKIT_VALIDATION=ON` | Build [offline validation tools](../validation/README.md) |
| `CONJKIT_CDM_CORPUS=PATH` | Include the [53-message decoder test](../io/README.md#verification) |
| `CONJKIT_UBSAN=ON` | Check undefined behavior with Clang or GCC |
| `CONJKIT_WARNINGS_AS_ERRORS=ON` | Fail on a compiler warning in conjkit sources. Every preset sets it. A sanitizer build keeps its warnings without failing |
| `CONJKIT_CLANG_TIDY=COMMAND` | Check each library source with [clang-tidy](../.clang-tidy) as it compiles |
| `CONJKIT_FUZZ=ON` | Build a [libFuzzer target](../fuzz/README.md) for each decoder, with Clang |
| `CONJKIT_FLIGHT=ON` | Restrict the build to reporting and types and [audit the archive](../cmake/check_flight.cmake). `CONJKIT_FRAME_LIMIT` optionally caps individual frames |

For a local numerical test run without an external corpus, use a C++23
toolchain and Python 3.9 or later.

```sh
cmake --preset validation
cmake --build --preset validation
ctest --preset validation
CONJKIT_CANDIDATE="$PWD/build/presets/validation/conjkit_candidate" python3 -B -m unittest discover -s validation -v
```

The [CLI preset](../README.md#verification) builds one executable from
[command families](../apps/conjkit). With `BUILD_TESTING=ON`, CMake checks
[which headers each family can use](../cmake/check_cli.cmake) at configuration
time. For example, trajectory readers cannot include command handlers.
The same check lists the private library headers the commands still
include. A new private include fails the configuration. So does a listed
include that is no longer used, so the list can only shrink.

Before relocating or extracting code, record the scientific output of the
24 bundled examples. Repeat the capture afterwards with the same toolchain
and build settings.

```sh
python3 -B tools/baseline.py capture --cli build/presets/cli/conjkit --out build/baseline/before
python3 -B tools/baseline.py capture --cli build/presets/cli/conjkit --out build/baseline/after
python3 -B tools/baseline.py compare build/baseline/before build/baseline/after
```

The comparison reads every number as written and reports each differing
value. It ignores release identity, timing and memory fields. Exit code 1
means at least one result changed.

Run `ctest --preset cli -L cli` for the process tests.
Each directory registers its own libraries and tests in its `CMakeLists.txt`,
using the helpers in [components.cmake](../cmake/components.cmake). Tests
that span components are in [tests/CMakeLists.txt](../tests/CMakeLists.txt).
A test that reproduces an acceptance case of the
[141560e review](verification/141560e.md#r13--evidence-by-acceptance-case)
carries the case ID as a label. For example, `ctest --preset cli -L '^f4\.grid$'`
runs `conjkit.grid`. The inventory lists
[each case label](test_inventory.md#review-case-labels).

The application also configures as its own project against an
[installed package](../README.md#use-the-installed-package). It then uses
only installed headers and libraries.

```sh
cmake -S apps/conjkit -B build/cli-only -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/stage" -DCONJKIT_DEPENDENCIES=FETCH
cmake --build build/cli-only --parallel 2
ctest --test-dir build/cli-only
```

CI repeats this build from a copy of the repository that holds no library
source directory.

To check public headers individually, configure `tests/consumer` with
`-DCMAKE_PREFIX_PATH="$PWD/stage" -DCHECK_PUBLIC_HEADERS=ON` after installation.
The consumer build compiles a translation unit for every installed header.
The host jobs also run the [screening benchmark](performance.md#screening-and-verification)
and check its results without imposing a timing threshold. On Linux the CLI
runs under AddressSanitizer and UndefinedBehaviorSanitizer. A separate
ThreadSanitizer job exercises parallel fleet searches and shared study execution.

The optional [viewer tests](../examples/encounter_view/README.md)
use the installed tools and saved studies. To reproduce the original 44 host cases,
use the recorded revision with the CLI and pinned corpus, then
[capture unabridged JUnit output](verification/141560e.md#r13--evidence-by-acceptance-case).
Run `python3 -B tests/study/test_evidence_index.py` to check the public
evidence reader.

## Earlier cross-platform results

Revision `79cd1d68f41835ad661254968dc51e9d6ad47ea6` used Release on
macOS 15.7.3 arm64 with CMake 4.2.3. Each configuration had a fresh
installation. Separate runs with the 53 CDMs passed 50/50 host and
50/50 fatal UBSan tests, each with nine installed examples.

| Compiler | Mode | CTest | Installed examples | Python validation tests |
| --- | --- | ---: | ---: | ---: |
| Apple Clang 17.0 | Default host | 49/49 | 9/9 | — |
| Apple Clang 17.0 | UBSan and validation | 49/49 | 9/9 | 123/123 |
| Apple Clang 17.0 | AddressSanitizer, UBSan and validation | 49/49 | 9/9 | 123/123 |
| Apple Clang 17.0 | Reporting only | 8/8 | 1/1 | — |
| GCC 16.2 | Host and validation | 49/49 | 9/9 | 123/123 |
| GCC 16.2 | Reporting only | 8/8 | 1/1 | — |

Ubuntu 24.04 arm64 with GCC 13.3, CMake 3.28.3 and Octave 8.4.0
passed the same UBSan and reporting-only counts. The largest measured
restricted frame was 352 bytes. The [stress replay](replay_study.md)
digest matched both macOS compilers. An embedded `add_subdirectory`
consumer reproduced 0.393469340287 with all three rate methods.

## Binomial endpoint audit

A direct sum from zero successes at 85 decimal digits exposed 17
one-step differences in 100 reported central endpoints. Nine were
inward. The [revised recurrence](sampling.md#numerical-method-and-reproducibility)
preserves a residual through the probability ratio, product and sum.
On both Apple Clang 17 and GCC 16.2, 7,975 interior endpoints passed
an independent check using 100-decimal-digit MPFR incomplete beta
evaluations or exact integer binomial sums. Of these, 7,048 were tight
and 927 were one step conservative at exact ties. The compilers agreed
bit for bit. No production or build dependency on MPFR was added.
The sample excludes the separate zero-hit and all-hit formulas. It
does not establish a universal rounding guarantee.

## Scope of the offline checks

- [Pair and catalog tests](../tests/trajectory_commands.py) check spacecraft
  identity and shared windows. [Fleet tests](../tests/fleet_cli.py) cover
  clipped and disjoint tracks. The [synthetic TraCSS comparison](tracss.md#check-the-workflow-offline)
  retains one match over 8 s and reports incomplete coverage when the entire week is required.
- [Trajectory Pc tests](../tests/advanced_pc_cli.py) distinguish missing
  velocity covariance from explicit zeros. [Multistep tests](../tests/multistep.cpp)
  check the separate velocity quality rules for orbital stages.
  [Window tests](../tests/path_sampling_cli.py) use analytic contact cases
  and a joint error model.
- The [reporting tests](../tests/reporting/test_reporting.cpp) include a
  648-point boundary grid, missing evidence, expired events, time overflow
  and recorded alerts. [Bounded replay](bounded.md) compares a 70-record
  trace and rejects truncation. Target hardware, full stack and timing
  remain unverified.
- The [fleet index](fleet_index.md) and [candidate comparisons](rescreen.md)
  use exhaustive scans to check coverage. These share a contact kernel.
  Separate analytical cases test the kernel itself. The [stress workload](replay_study.md)
  recovers 2,048 planted contacts and detects a dropped contact even
  after the worker recomputes its packet digest.
- The [installed examples](../tests/consumer/CMakeLists.txt) exercise
  the exported components and verify that ground libraries are absent
  from the restricted package. The [orbital sampling](orbital_sampling.md)
  checks include 5,000 circular passes. The optional product corpus
  supplies 106 full inertial state covariances.

## Static checks, fuzzing and coverage

Every preset builds with `-Wall -Wextra -Wpedantic -Wshadow
-Wfloat-conversion` and treats a warning as an error. Configure with
`-DCONJKIT_WARNINGS_AS_ERRORS=OFF` to build with a compiler that reports
a warning these sources have not met.

```sh
python3 -m pip install --only-binary=:all: --no-deps -r requirements/lint.lock
ruff check .
cmake --preset tidy
cmake --build --preset tidy
```

`ruff` checks every Python tool, test and validation script for errors
with the rules in [ruff.toml](../ruff.toml). The tidy preset runs
clang-tidy on the libraries with the checks in
[.clang-tidy](../.clang-tidy), which also records why each excluded check
is left out. The command-line tool is not covered, because its JSON
parser does not compile under the Clang release that the pinned
clang-tidy is built from. Both versions are pinned in
[lint.lock](../requirements/lint.lock). On macOS the pinned clang-tidy
needs the SDK path, so configure with
`-DCONJKIT_CLANG_TIDY="clang-tidy;--extra-arg=-isysroot;--extra-arg=$(xcrun --show-sdk-path)"`.

The [decoder fuzz targets](../fuzz/README.md) cover the CDM, OEM, OCM, CSV
and epoch readers. Their saved inputs are replayed in every test run.

```sh
cmake --preset coverage -DCONJKIT_DEPENDENCIES=FETCH
cmake --build --preset coverage
python3 -B tools/coverage.py build/presets/coverage
```

The [coverage tool](../tools/coverage.py) runs the tests of a Clang build
with source coverage and prints the lines executed in each directory of
shipped sources. Tests, examples, validation drivers and dependencies are
left out. CI publishes the same table in the summary of its coverage job.

## External numerical comparison

The [strict Pc2D check](../validation/release.md) requires a trusted
MATLAB capture with identical decoded inputs. None is available. The
native batch met the 10⁻¹² relative tolerance on [53/53 independent
calculations](#high-precision-diagnostics). All 53 values [agree with the
workbook](coverage.md#agreement-with-the-cara-workbook) at 10⁻⁶ relative,
the tolerance of CARA's own plane integral. The largest relative
difference is 1.54 × 10⁻⁸. Both strict workbook comparators also require
10⁻¹² against the workbook and exit with status 1 for the same 50 differences.
All 212 inclusive decisions agree (53 values at 10⁻⁸, 10⁻⁷, 10⁻⁶ and 10⁻⁴).
Workbook and [Octave results](../validation/engine.md#gnu-octave-comparison)
are diagnostics.

## Ground review comparisons

In the [ground review](verification/ground_review.md#c10-final-comparison-inventory), advancing positions
to closest approach accounted for most of the row 8 difference. Covariance
rotation and projection dominated row 46. The [trace driver](../validation/plane_diagnosis.py)
substituted Octave intermediates in the order below. Each entry is the
signed change from the preceding step divided by the original independent
disk probability. Contributions depend on substitution order.

| Incremental relative change from independent disk | Row 8 | Row 46 |
| --- | ---: | ---: |
| Advance individual positions to closest approach | −8.56690 × 10⁻¹¹ | −9.44522 × 10⁻¹¹ |
| Rotate covariance to the inertial frame | −1.95196 × 10⁻¹⁵ | +3.06534 × 10⁻⁹ |
| Form encounter basis and projected covariance | +2.33586 × 10⁻¹⁵ | +7.89287 × 10⁻⁹ |
| Form principal coordinates | +3.13520 × 10⁻¹⁶ | +1.52640 × 10⁻¹⁰ |
| Evaluate final disk integral | −1.73627 × 10⁻¹⁶ | +1.04722 × 10⁻¹⁵ |

Both decoders agree on SI states, RTN position covariances and radii for
these rows. Octave differs from the workbook by 4.19 × 10⁻⁹ relative on
row 46. These substitutions cannot establish how a particular MATLAB
release produced the archive.

The [physical cut sweep](../validation/test_physical_cuts.py) brackets
the analytical Rayleigh probability at 180 decimal digits over 68
neighboring radii. All 68 local decisions agree with the high-precision
comparison on the tested host. Rounding to binary64 before comparison
changes two decisions. Relative tolerance alone cannot guarantee a
decision at equality.

## Direct selector diagnostic

The direct Octave run preceded the [SI decoder change](verification/141560e.md#r05--si-decoding-and-identity).
All 53 radii, 636 state components and 2,226 independent RTN covariance
entries matched Conjkit bit for bit. Rotated covariances differed.
Rounding once in SI later changed [seven state components](../validation/native_trace.md#all-case-error-budget)
by one binary64 step.

The run called the pinned `PcMultiStep` twice per CDM, once automatically
and once with all three analytical stages forced. It used the original
reader and RTN rotation, disabled cross-correlation and kept the default
5,810-node reduction. Missing `datetime` support prevented use of the CDM
wrapper. The direct path used a local `strlength` adapter for one ASCII
diagnostic string and bypassed time conversion, correlation and sampling.

| Native result compared with direct Octave | Automatic | All three forced |
| --- | ---: | ---: |
| Final family | 53/53 | 53/53 |
| Exact final method code | 30/53 | 53/53 |
| Final value within the stage tolerance | 32/53 | 53/53 |
| Inclusive decisions on the final value | 212/212 | 212/212 |
| Exact reduction code when reached | 6/29 | 25/53 |
| Plane value | 3/53 | 3/53 |
| Reduction value | 28/29 | 52/53 |
| Integrated value | 3/3 | 53/53 |
| Stage flag sets | 85/85 | 159/159 |

On automatic rows 28–48 and 50–51, Octave accepted code 20 based
on low mass and agreement with the plane. Native refinement used
code 25. Forced reductions add rows 14, 16, 17, 19 and 24. All 28
differently coded reductions passed the numerical tolerance. Replaying
the measured reduction conditions through the
[reference branch profile](../validation/native_trace.md) gave the
observed variant on 29/29 automatic and 53/53 forced reductions.
No direct case exercised code 26 or substitution 36.

Row 52 was the one numerical reduction failure. The direct call chose
a peak at −4,663.1367 s and gave 1.7979294 × 10⁻¹¹. The native reduction
gave 1.3119236 × 10⁻⁶. Both automatic calls adopted code 35. Their
integrated values agree within 10⁻³ relative. The 3D warning on rows
53 and 54 remains visible. An independent final review field and
dynamic call order are unavailable. This run cannot verify MATLAB.

## Density correlation and plane accuracy

The automatic plane calculation was losing precision when density errors
were correlated. Forming a binary64 cross block before projecting could
erase part of the narrow variance. On the 53 CDMs, retaining extra digits
only in the outer product still left six misses. Conjkit now also retains
the original RTN sensitivities during rotation. This keeps the input
geometry and both cross terms in compensated arithmetic through projection.

With the [external inputs configured](../validation/engine.md#gnu-octave-comparison),
run `cmake --build --preset validation --target conjkit_verify_selector_planes`.
The [independent check](../validation/selector_planes.py) verifies every
original CDM, reads the two density responses, rotates them in Decimal
arithmetic and projects them into a Householder basis. It subtracts both
cross terms in this plane and evaluates the disk using Cartesian moments.
The check uses the same binary64 input values and a relative limit of
10⁻¹². It needs neither Octave nor NumPy.

| Native plane vs independent mathematics | Before, 2cd4fd7 | After | Worst relative error after |
| --- | ---: | ---: | ---: |
| Correlation enabled | 32/53 | 53/53 | 7.27 × 10⁻¹⁴ or less |
| Correlation disabled | 53/53 | 53/53 | 1.01 × 10⁻¹³ or less |

With correlation enabled the largest initial error was 3.80 × 10⁻⁹ on
row 40. One of the 21 failures was an adopted value, on row 22. All
24 selected plane values in each setting now pass. The independent
comparison also agrees at all 424 plane thresholds. These checks cover
the disk stage even when a later method supplies the final value.

## Full Octave comparison

The [Octave replay](verification/141560e.md#r11--external-comparisons-and-fixed-trials)
agreed with Conjkit on all 424 automatic threshold decisions. Each stage
denominator counts only the cases that reached that stage.

GNU Octave 11.3.0 ran the pinned CARA sources on all 53 CDMs with
[temporary date and text support](../validation/engine.md#gnu-octave-comparison).
Both timestamps through milliseconds and the identifiers matched in all
159 parameter records. With density correlation disabled, the wrapper
reproduced the earlier direct run bit for bit on all 53 selected values,
85 reached stages, 159 forced values and 3,816 inertial covariance entries.
The separate plane capture matched Conjkit on 1/53 raw and 3/53 adjusted
disk values.

| C++ agreement with CARA in Octave | Automatic, correlation on | Automatic, correlation off | Forced, correlation off |
| --- | ---: | ---: | ---: |
| Selected method family | 53/53 | 53/53 | Unreported |
| Exact selected code | 29/53 | 30/53 | Unreported |
| Selected value within tolerance | 30/53 | 32/53 | Unreported |
| Inclusive decisions on selected value | 212/212 | 212/212 | Unreported |
| Plane probability | 4/53 | 3/53 | 3/53 |
| Reduced count | 27/29 | 28/29 | 52/53 |
| Integrated count | 1/3 | 3/3 | 53/53 |

The relative tolerances are 10⁻¹² for the plane and 10⁻³ for both Hall
counts. On row 52 the forced reductions disagree at 10⁻⁸, 10⁻⁷ and 10⁻⁶.
Both are below 10⁻⁴. With correlation enabled, both selectors adopt
code 35 on that row. Conjkit combines the straight and curved encounter
windows, giving a duration fraction of 0.35745. CARA's rate window gives
0.04952. Only Conjkit's value exceeds the 0.05 warning threshold.

Of the 24 selected disk results, 21 disagree with CARA in each setting.
For 20 of those rows the 10⁻¹² intervals around the independent mass and
the CARA value do not overlap. Row 9 has overlapping intervals, but the
native value differs from CARA by about 1.48 × 10⁻¹² with correlation on
and 1.47 × 10⁻¹² with it off. Across all 53 plane calls, 47 and 48 pairs
of intervals are disjoint, respectively. Every adopted reduction passes
the numerical comparison. All exact selection code differences pair
Conjkit's refined surface integral (25) with CARA's cubature (20).

The differences below use the CARA count in Octave as the denominator.

| Worksheet row, correlation on | Conjkit integrated count | CARA in Octave | Relative difference |
| --- | ---: | ---: | ---: |
| 53 | 1.4075574163 × 10⁻¹⁰ | 1.4034560338 × 10⁻¹⁰ | +0.29223% |
| 54 | 2.8165805260 × 10⁻¹² | 2.8074241262 × 10⁻¹² | +0.32615% |

## Correlated 3D counts

On rows 53 and 54, the choice of expansion point explains most of the
difference between the integrated counts. The [native Hall model](hall.md) includes
correlation when it finds the most likely coincident positions. [CARA's 3D calculation](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m#L831-L874)
finds the positions using separate object covariances and then applies
correlation to the relative covariance. A local experiment changed only
the covariance used to find those positions. It reduced the differences
to −0.06250% and −0.06820%. Tightening time and angular integration alone
changed each relative difference by less than 8 × 10⁻⁹. The production
estimator retains the joint calculation.

An independent [local check](../validation/hall_geometry.md) used complex-step derivatives and a constrained
solve at the captured peaks on rows 52–54. It matched six native squared
Mahalanobis distances within 3.2 × 10⁻¹⁰ relative. A 24-point Gauss-Hermite
time integral agreed with the native counts within 3.75 × 10⁻⁶ relative.
It reused captured angular nodes and native estimates for time node
placement. This checks the local model on these three cases. It cannot
establish a global physical error bound or equivalence to MATLAB.
The six distance checks used a separate private C++ probe.

The [full rate replay](../validation/hall_geometry.md#replaying-the-full-rate-history)
recomputed all 735 epochs in rows 52–54. Using separate centers and
CARA's recorded trapezoidal time mesh recovered all three counts within
1.1 × 10⁻⁹ relative. On the same mesh, including correlation in the
center solve raised the counts on rows 53 and 54 by 0.35495% and
0.39462% of the original values. Changing the time integration then
removed 0.06254 and 0.06809 percentage points. The residual to C++ was
less than 0.00038 percentage points in magnitude on each row.

A [direct nonlinear crossing integral](../validation/hall_geometry.md#direct-nonlinear-crossing-integral)
uses the original CDMs and independently solves for crossings of the
2 m sphere. It shares the epoch uncertainty and two-body assumptions.
It propagates perturbed states through the crossing without fitting a
Gaussian to the propagated positions. The percentages below use this
direct count as the denominator.

| Row | Direct count | Conjkit vs direct | CARA in Octave vs direct |
| --- | ---: | ---: | ---: |
| 52 | 1.5328685 × 10⁻⁶ | +0.000589% | +0.02062% |
| 53 | 1.4075648 × 10⁻¹⁰ | −0.000522% | −0.29190% |
| 54 | 2.8165729 × 10⁻¹² | +0.000271% | −0.32482% |

Conjkit retains the joint calculation. It agrees with the direct integral
on 3/3 counts at 0.1% and 12/12 threshold decisions. Agreement with CARA
in Octave remains 1/3 at 0.1%. The independent
integral follows the dominant encounter branch in these three messages.
It cannot rule out distant crossings or certify physical accuracy.

Replaying the three original CDMs after the covariance changes moved
the native counts by at most 3.55 × 10⁻¹¹ relative to the
[archived comparison](../validation/README.md#plot-the-archived-workbook-and-correlated-count-comparisons).
Against the archived Octave counts, the signed differences on rows 52–54
are −0.02002%, +0.29223% and +0.32615%. The updated conditioning leaves
the two discrepancies above 0.1%.

## High-precision diagnostics

The [ground review](verification/ground_review.md#c10-final-comparison-inventory) compared Conjkit
with an [independent Decimal calculation](../validation/README.md#separating-projection-from-integration)
using identical decoded binary64 states and covariances. Each row uses
the second quantity as the denominator and a relative tolerance of 10⁻¹².

| Compared quantities | Within tolerance | Largest relative difference | Sheet row |
| --- | ---: | ---: | ---: |
| Native disk and moment series on the same projected plane | 53/53 | 1.17 × 10⁻¹³ | 53 |
| Moment series on native and independently projected planes | 53/53 | 4.92 × 10⁻¹⁴ | 54 |
| Native disk and independent projection plus moment series | 53/53 | 1.00 × 10⁻¹³ | 53 |

The [projection](geometry.md#encounter-projection) retains residuals
through the RTN rotation and aligns the projected covariance factor
before rounding. This reduces loss of significant digits in a narrow
variance and mean. The [synthetic correlated and independent tests](../tests/uncertainty.cpp)
use principal means of 40 km and 5 m.

The [generator tests](../validation/test_generate.py) exercise eight
additional oblique examples and two explicitly rejected conditioning
cases. A seeded sample of 128 further encounters varies orientation,
relative speed, separation and the ratio of RTN deviations. The
independent moment comparison passes all 128 with no threshold changes.
The tests generate the inputs locally and recompute the independent
probability for every case.

The independent and workbook tolerance intervals are disjoint for
49 of the 53 external cases. The [audit](../validation/precision.py)
compares the endpoints as exact fractions of the two reported values.
The independent series uses convergence checks. These checks do not
supply a rigorous bound on arbitrary encounters or validate the
underlying physical model.

## Repeating the same calculations on two compilers

The initial three-argument standard library hypotenuse gave different
binary speeds on 23 of 53 cases under Apple Clang and GCC on this machine.
The difference changed the native probability on 49. A synthetic velocity
of (1, 3, 11) m/s also crossed an inclusive speed limit at the binary64
square root of 131. A [regression test](../tests/encounter.cpp) exercises
the same comparison at three binary scales.

With the explicit [vector norm calculation](geometry.md#encounter-projection),
both compilers produced identical geometry across the 53 cases.
The final disks differed by one binary64 step on rows 23 and 48 and
three steps on row 52. Some refinement deltas differed. Both compilers
passed all 53 native mathematical comparisons. These observations cover
one host and two toolchains.
