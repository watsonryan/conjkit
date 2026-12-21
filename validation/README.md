<!-- @file README.md
     @brief Check the native Pc2D calculation against independent mathematics and external evidence.
     @author Watson -->

# Numerical comparison

The native adjusted disk probability agreed with an independent calculation
on [53/53 CDMs](release.md#observed-results) at 10⁻¹² relative tolerance.
It differs from the workbook by at most 1.54 × 10⁻⁸ relative. All 53
values agree with the workbook at 10⁻⁶ relative, the [tolerance of CARA's
own plane integral](../docs/coverage.md#agreement-with-the-cara-workbook),
and 3/53 reproduce it at 10⁻¹². All 212 threshold decisions agreed in
both comparisons. The C++ estimator receives only the numerical inputs.
The validation tools compare its output with each reference separately.

| Calculation or comparison | Procedure and evidence |
| --- | --- |
| Native disk accuracy | [Numerical study](release.md) and [stage diagnostics](#separating-projection-from-integration) |
| Installed CLI and provider CDMs | [Replay the public CARA files](#replay-the-public-cara-files) |
| All-pairs screening and CSieve association | [Synthetic OCM example and TraCSS workflow](../docs/tracss.md) |
| Plane with and without density correlation | [Decimal disk moments](../docs/verification.md#density-correlation-and-plane-accuracy) |
| Effect of correlation on the 3D expansion point | [Full rate replay](hall_geometry.md#replaying-the-full-rate-history) |
| Correlated 3D counts | [Nonlinear crossing integral from the original CDMs](hall_geometry.md#direct-nonlinear-crossing-integral) |
| CARA plane, decoder and selector | [GNU Octave workflow](engine.md#gnu-octave-comparison) and [measured results](../docs/verification.md#full-octave-comparison) |
| Independent MATLAB calculation | [Strict check](release.md) and [capture instructions](engine.md#capture-the-reference-plane) |
| Archived workbook | [Adjusted Pc2D comparison](#adjusted-pc2d) |
| Sources of numerical differences | [All-case error budget](native_trace.md#all-case-error-budget) |
| Sampling pilot | [Preregistration, checkpoints and confidence limits](cohort_audit.md#small-replication-pilot) |
| Two external engine traces | [Binary capture comparison](#binary-capture-traces) |

The core validation tools run offline with Python 3.9 or later and the standard
library. The synthetic test suite also needs Git and a C++23 compiler or
a built [candidate executable](candidate.md). Its optional synthetic engine
test runs when Octave is present. The optional Hall checks use NumPy.
Run from the repository root.

```sh
python3 -B -m unittest discover -s validation -v
```

For checks on the 53 external cases, set `HANDOFF` to the original reference
bundle, `CARA` to the [pinned CARA checkout](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd)
and `CONJKIT_CANDIDATE` to the native validation executable. Keep generated
evidence private. Use fresh output paths for each run.

## What each comparison needs

The [fetch script](fetch_cara.py) checks out the pinned public revision and
verifies the 53 messages and workbook against the recorded SHA-256 manifest.
It needs Git and network access. The reference bundle is not public.

| You have | You can rerun |
| --- | --- |
| A clone | The offline tool tests above and the [portable numerical report](#portable-numerical-report) |
| The public messages, `fetch_cara.py --out build/cara` (2 MB) | The [CLI replay](#replay-the-public-cara-files) of 53 messages against the independent Decimal integral and the published workbook |
| A complete public checkout, `fetch_cara.py --out build/cara --full` (900 MB) | The comparisons under [orbital and region studies](#orbital-and-region-studies) that take only `"$CARA"`, such as the uncertainty, Alfano plane, independent geometry and Kepler references |
| GNU Octave as well | The [Octave workflow](engine.md#gnu-octave-comparison) and the `--octave` probes |
| The reference bundle, `HANDOFF` | The forced workbook comparison on all 53 rows and the selector, precision, trace and long Monte Carlo comparisons |
| MATLAB | The [strict check](release.md) |

With `--full`, set `CARA` to the output directory itself.

## Replay the public CARA files

Fetch the messages into a new directory. The script prints the verified
fixture directory. The [CLI replay](cdm_cli.py) checks the same SHA-256
manifest of the 53 messages and workbook. It uses the states, covariances
and combined radii from the messages. No handoff files or external
numerical engine are needed.

```sh
fixtures=$(python3 -B validation/fetch_cara.py --out build/cara)
python3 -B validation/cdm_cli.py build/presets/cli/conjkit "$fixtures" \
  > build/cdm-comparison.csv
```

With an existing pinned checkout, pass `"$CARA/DataFiles/PcTestCaseCDMs"`
as the fixture directory.

The CLI assumes independent errors. Its 1 m/s speed limit excluded one
encounter. For the other 52, the largest relative difference from the
independent Decimal projection and disk integral was 1.005 × 10⁻¹³ or less.
All 52 met the 10⁻¹² limit. Of these, 49 were within half a printed unit
of the provider's Pc. The CSV retains the three discrepancies and the
excluded encounter. The provider comparison uses the printed precision
and has no effect on the independent tolerance check.

The replay also reads each message's published `Pc2D` from the verified
workbook. An estimate agrees when it is within 10⁻⁶ relative or 10⁻³⁰⁰
absolute, the [tolerance of CARA's own plane integral](../docs/coverage.md#agreement-with-the-cara-workbook).
All 52 agreed and no decision at 10⁻⁸, 10⁻⁷, 10⁻⁶ or 10⁻⁴ changed. The
largest relative difference was 1.54 × 10⁻⁸ on worksheet row 46. The
median was 2.49 × 10⁻¹¹ and 3 estimates reproduced the workbook at 10⁻¹².

The summary on standard error reports these counts under `workbook`.
The CSV adds `sheet_row`, `workbook_pc`, `workbook_relative_difference`,
`workbook_within_1e_12` and `workbook_agrees`. The replay exits with
status 1 if an eligible estimate fails the independent check, falls
outside the workbook tolerance or changes a threshold decision.

## Portable numerical report

Run the [portable checks](portable.py) without a provider archive, MATLAB
or third-party Python packages. A failed comparison returns a nonzero exit
code. The target writes `report.md` and `report.json` to
`build/presets/validation/portable`. The JSON preserves individual values,
references, errors and rejected inputs.

```sh
cmake --preset validation
cmake --build --preset validation --target conjkit_verify_portable
```

| Check | Reference and acceptance |
| --- | --- |
| Eight plane methods × 128 synthetic encounters | Independent [Decimal projection](projection.py) and [region moments](planes.py). Each relative error must be at most 10⁻¹². |
| 82 fixed disk cases | Separate [Cartesian series](moments.py) on the known relative covariance. Same 10⁻¹² limit. |
| 18 finite-window entry counts | Independent radial integral below. Relative error at most 10⁻⁸. |
| Four invalid or unsupported cases | Exact errors for low speed, singular joint covariance, excessive conditioning and a remote tail. |

The fixed [sweep](sweep.cpp) varies relative speed from 0.125 to
16,384 m/s, inter-object correlation from −0.75 to 0.984375 and the
ratio of transverse variances from 1 to 2³³. A separate tail series
varies miss distance from 0 to 36 m and radius from 2⁻¹⁶ to 0.125 m.
The 0.125 m/s minimum is a test setting. A real encounter at that
speed may violate the constant-velocity assumption. A ratio of 2³⁴
exceeds the [disk kernel's conditioning limit](../docs/pc.md).
The 40 m tail case must return a range failure. Neither refusal
provides a probability of zero.

For the entry reference, use a fixed relative Gaussian position error
with isotropic variance σ² = (1 − ρ) m² and deterministic velocity.
Let R be the radius divided by σ and L the distance traveled from
closest approach to either time endpoint divided by σ. At transverse
distance u in units of σ, the upstream sphere surface lies at
−h = −√(R² − u²). An entry requires the initial along-track error to
be between −L − h and L − h. Integrating its normal probability
against the Rayleigh density and changing variables gives

```text
E[N] = ∫₀ᴿ h exp((h² − R²)/2) [Φ(L − h) + Φ(L + h) − 1] dh.
```

The [reference](portable.py) evaluates this expression by parts with
100-digit Decimal arithmetic. The native method integrates inward flux
over a sphere and time. This case permits one entry at most and excludes
initial occupancy without an inward crossing. The comparison does not
bound curved-orbit approximation error.

### Compare builds

Keep each report in its own directory. The comparison checks every
recorded region error and recomputes the sweep references. For each
pair of builds it divides the absolute difference in native values by
the independent reference and applies the same limits. Only the fixed
sweep uses identical inputs across builds. The seeded RTN generator
uses platform math functions, so the other 128 cases are scored within
each build.

```sh
python3 -B validation/portable.py --compare build/*/portable/report.json
```

Local 0.4.0 checks passed all 1,128 comparisons per build on macOS
ARM64 with Apple Clang 17, LLVM Clang 23 and GCC 16, macOS x86-64
with Apple Clang 17 under Rosetta, and Linux ARM64 with GCC 13.
The largest pairwise relative spread was 5.60 × 10⁻¹⁶ for disk mass
and 2.75 × 10⁻¹⁶ for the finite-window counts. These are observed results
on the specified inputs. [External comparisons](../docs/coverage.md)
and the [row 45 diagnostic](rare_event.md) have separate criteria.

For optional NumPy studies, schema validation and syntax checks, install
the pinned tools in an isolated CPython 3.9–3.12 environment.

```sh
python3 -m venv build/checks
build/checks/bin/python -m pip install --only-binary=:all: --no-deps -r requirements/validation.lock
build/checks/bin/python -m pip check
. build/checks/bin/activate
python3 -B -m unittest discover -s validation -v
```

## Reproduce the 141560e comparison

The [frozen inventory](expected_141560e.csv) binds all 53 worksheet rows,
their raw CDM digests, workbook references, fixed trial plans and measured
analytical results. The original and revised observations were captured on
Apple Clang 17, arm64, Release, with contraction disabled. Use the
[original source revision](../docs/verification/141560e.md#r00--frozen-baseline) at
`141560e7ac7db1ba411e74aaba0cb121760351e4` in its own build for the
`original` lane. Use the revised decimal decoder in a separate build for
`si`. No production mode selects the original decoder.

With `CONJKIT_VALIDATION=ON`, set `HOST` to the matching build, `HANDOFF`
to the original handoff root and `CARA` to the pinned NASA source tree.
Use absolute paths. Set `LANE=original` or `LANE=si` and create a separate
`OUT` directory for each. Run `orbital.py` from the source tree for that
build. Run `parity_141560e.py` from the revised source tree.

```sh
rc=0
python3 -B validation/orbital.py "$HOST/conjkit_orbital" "$HANDOFF" \
  "$CARA/DataFiles/PcTestCaseCDMs" "$OUT/orbital.json" --workers 1 || rc=$?
printf '%s\n' "$rc" > "$OUT/orbital.status"
test "$rc" = 1
python3 -B validation/parity_141560e.py "$OUT/orbital.json" \
  --lane "$LANE" > "$OUT/matrix.json"
```

The first comparison returns 1 because the workbook discrepancies remain.
The second returns 0 for an exact reproduction of the 212 named numerical
cells, selected methods, attempts, stage flags, review status and inclusive
cuts. A platform difference in binary64 results appears in `changes` even
when the original tolerance remains satisfied. The separate
`numerical_equivalence` result stays false on the reviewed study.

Both decoders gave the same workbook scores. Of 53 cases, 3 plane
values, 52 reductions, 53 integrations and 32 selected values met their
respective tolerances. [Rounding once in SI](../io/README.md#pinned-decoder-comparison)
changed 26 of 212 binary64 values (6 plane, 7 reduced, 7 integrated,
6 selected). No threshold decision changed between decoders.

On row 52 the forced reduction gave 1.311923640961434e-6 against the
workbook's 1.7979607001859226e-11, crossing 10⁻⁸, 10⁻⁷ and 10⁻⁶.
Flags 111 and 11 led to integrated code 35 with 1.3094808167755501e-6,
within 0.1% of the workbook's 1.3099446898632536e-6.
The [checkpoint audit](cohort_audit.md) checks the statistical study separately.

## Separating projection from integration

[precision.py](precision.py) runs a fresh batch and writes one JSON report.

```sh
mkdir -p build
python3 -B validation/precision.py --handoff "$HANDOFF" \
    --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --driver "$CONJKIT_CANDIDATE" \
    --require-math > build/precision.json
```

The [independent projection](projection.py) starts with the same binary64
states and RTN covariance blocks as the C++ calculation. It rotates each
block into inertial coordinates, adds them under the independence assumption
and constructs the encounter plane with a Householder reflection. All
these steps use 160-digit Decimal arithmetic.

The [disk moment expansion](moments.py) evaluates two distributions. One
uses this independent projection. The other uses the native plane mean
and covariance converted exactly from binary64. The calculation repeats
at two working precisions and truncation orders. Failure to resolve a
probability stops the audit. Agreement of the two series expansions checks
convergence without providing a certified error bound. See the
[mathematical description](../docs/pc.md#independent-checks).

Each relative difference uses the right-hand quantity as the denominator.

| Field | Left | Right |
| --- | --- | --- |
| `integration` | Native disk | Decimal disk on the native plane |
| `projection` | Decimal disk on the native plane | Decimal disk on the independently projected plane |
| `native_to_full` | Native disk | Decimal disk on the independently projected plane |
| `full_to_workbook` | Decimal disk on the independently projected plane | Archived workbook probability |
| `native_to_workbook` | Native disk | Archived workbook probability |

With `--require-math`, exit 0 requires the first three comparisons to pass
on every row at 10⁻¹² relative tolerance and zero changes to the four
threshold decisions against the independent result. A disagreement returns
1. Without the flag, exit 0 means the audit completed. Invalid inputs,
unavailable references and numerical or driver failures return 2, 3 and 4
respectively.

The two workbook comparisons are diagnostics. The `incompatible_rows` list
uses exact rational endpoints to identify rows where the reported Decimal
and workbook values admit no common answer at the specified tolerance.
All stages share the same input decoder and physical assumptions. This
audit cannot validate the CDM interpretation or the physical model.

## Adjusted Pc2D

Compare a fresh [native candidate CSV](candidate.md) with the external
workbook. The status and exit code score strict reproduction at 10⁻¹²
relative. On the recorded inputs, this command exits with status 1 because
50 of the 53 adjusted probabilities differ beyond that tolerance. The
`agreement` record of the same report scores the rows at the [tolerance
of CARA's own plane integral](../docs/coverage.md#agreement-with-the-cara-workbook).
All 53 agree.

```sh
python3 -B validation/compare.py pc2d --handoff "$HANDOFF" \
    --fixtures "$CARA/DataFiles/PcTestCaseCDMs" candidate.csv > comparison.json
```

[compare.py](compare.py) verifies the SHA-256 digests of
`experiments/replay/fixtures.sha256` and `experiments/evidence/replay.csv`
and reads the `reference` column of the latter. The candidate CSV requires
five columns in any order.

| Column | Required value |
| --- | --- |
| `id` | CDM filename stem from the manifest |
| `sheet_row` | Matching workbook row, 2 through 54 |
| `target` | `Pc2D` for the 53 adjusted cases |
| `status` | `ok` |
| `disk` | Probability in [0, 1] as a round-trip binary64 decimal |

The comparator ignores any candidate-supplied reference values and error
columns. It requires all 53 adjusted results within 10⁻¹² relative error
and no changes to the binary64 `>=` comparisons at 10⁻⁸, 10⁻⁷, 10⁻⁶ and
10⁻⁴. The report separates bit identity, relative tolerance and threshold
crossings. Its `agreement` record counts the rows within 10⁻⁶ relative or
10⁻³⁰⁰ absolute. That record passes when all 53 agree and no decision
changes. It does not alter the status or exit code. An external capture can also contain one `Pc2D_NoAdj` row per
case. Only the separate `pc2d-raw` diagnostic scores these unadjusted rows.
The native driver produces adjusted results only.

For `pc2d`, `pc2d-raw` and `trace-set`, the `--fixtures` option verifies all
53 original CDMs and the workbook against the manifest. Without it the
report records zero raw files verified. Keep the JSON and exit status for
each `compare.py` invocation.

| Exit | Status | Meaning |
| --- | --- | --- |
| 0 | `pass` | All selected checks passed |
| 1 | `fail` | At least one comparison failed |
| 2 | `invalid` | Invalid data, incomplete candidate or incorrect digest |
| 3 | `reference_unavailable` | A required reference input could not be read |
| 4 | `driver_failed` | A trace records an exception or skipped call |

## Binary capture traces

These commands compare two supplied external traces. The native estimator
does not export a reference engine's internal branch sequence.

The TSV format follows the handoff's `experiments/oracle/export_cara_cases.m`
driver. This synthetic example declares a mode and records a binary64
value of 1 and a logical flag.

```text
mode	status	field	row	column	type	value
decoded	returned	-	-	-	-	-
decoded	returned	HBR	1	1	double	3ff0000000000000
decoded	returned	params.branch	1	1	logical	0
```

Match one pair of files by mode, field and one-based matrix coordinates.

```sh
python3 -B validation/compare.py trace reference.tsv candidate.tsv > trace.json
```

The comparison requires exact type, status, logical value and binary64
bits, including signed zeros and NaN payloads. Mode declarations precede
the fields for that mode. An `exception` or `skipped_decode_failed` status
takes precedence over ordinary differences, even when both drivers failed.
The report preserves reference order and appends extra candidate fields.
An XOR mask identifies differing bits. ULP distance counts representable
numeric steps with both signed zeros at the same location. Undefined or
unrepresentable metrics appear as JSON `null`.

To compare [full analytic captures](engine.md#full-analytic-capture), supply
directories of `<id>.tsv` files. The tool requires all 53 manifest IDs in
each directory and the four modes `decoded`, `rawDefault`, `crossOff` and
`forcedThree` in each reference file. It reports both driver failures and
ordinary mismatches by ID.

```sh
python3 -B validation/compare.py trace-set --handoff "$HANDOFF" \
    --fixtures "$CARA/DataFiles/PcTestCaseCDMs" \
    "$REFERENCE_TRACES" "$CANDIDATE_TRACES" > traces.json
```

The comparator records SHA-256 hashes and checks only captured fields.
Keep the original inputs, MAT records, runtime versions, effective options
and floating-point environment with the traces. Checksums alone cannot
establish provenance. Workbook agreement cannot establish live binary
identity or automatic method selection.

## Independent plane capture

Use [capture.py](engine.md) for external evidence with independent CDM
decoding. The [strict check](release.md) requires a verified MATLAB
capture and compares its adjusted results with the native calculation.

A separate low-level diagnostic uses [plane_inputs.py](plane_inputs.py)
and [capture_plane.m](capture_plane.m) to isolate the effect of sharing
the Python decoder. The binary file contains 26 little-endian binary64
values per case, beginning with the worksheet row and radius. Each body
contributes three position components, three velocity components and six
lower-triangular RTN covariance entries. This diagnostic shares the native
driver's decoded inputs and cannot serve as independent capture evidence.

## Orbital and region studies

Build the native validation workers and run all default tests from the
repository root. The independent region comparison needs Python 3.9 or
later. With no external inputs it runs the reproducible 128-case synthetic
set. The numerical trajectory reference uses only the standard library.

```sh
cmake -S . -B build/check -DCMAKE_BUILD_TYPE=Release -DCONJKIT_VALIDATION=ON
cmake --build build/check --parallel
ctest --test-dir build/check --output-on-failure
CONJKIT_CANDIDATE="$PWD/build/check/conjkit_candidate" python3 -B -m unittest discover -s validation
cmake --build build/check --target conjkit_verify_planes
python3 -B validation/simulation_reference.py
```

For external comparisons, export `HANDOFF` and `CARA` as described in
[release.md](release.md). The fixture readers verify pinned bytes. The
additional uncertainty and ephemeris scripts require a Git object database
with the pinned source revision and relevant data objects.

Run each command separately and retain its exit status. The last four
commands start Monte Carlo studies. The largest (`--precision-cap 20000000`)
runs 138,248,007 trials across 21 cases. Use `--workers` to set the number
of concurrent processes for `orbital.py` (default 4).

```sh
b=build/check
fixtures="$CARA/DataFiles/PcTestCaseCDMs"
cmake --build "$b" --target conjkit_verify_planes
python3 -B validation/uncertainty_reference.py "$CARA" "$b/test_uncertainty"
python3 -B validation/plane_reference.py "$CARA" "$b/conjkit_plane_reference" "$b/plane-reference.json" --suite alfano
python3 -B validation/plane_reference.py "$CARA" "$b/conjkit_plane_reference" "$b/all-plane-assertions.json"
python3 -B validation/geometry_reference.py "$CARA" "$b/conjkit_geometry_reference" --check independent
python3 -B validation/credibility_reference.py "$CARA" "$b/conjkit_credibility_reference"
python3 -B validation/ephemeris_reference.py "$CARA" "$b/test_ephemeris_pc"
python3 -B validation/ephemeris_reference.py "$CARA" "$b/test_ephemeris_pc" --octave --check refinement
python3 -B validation/ephemeris_reference.py "$CARA" "$b/test_ephemeris_pc" --crossing
python3 -B validation/peak_reference.py "$CARA" "$b/conjkit_orbital"
python3 -B validation/kepler_reference.py "$CARA" "$b/conjkit_kepler_reference" "$b/kepler.json"
python3 -B validation/orbital.py "$b/conjkit_orbital" "$HANDOFF" "$fixtures" "$b/analytical.json"
python3 -B validation/orbital.py "$b/conjkit_orbital" "$HANDOFF" "$fixtures" "$b/ensemble.json" --trials 262144
python3 -B validation/orbital.py "$b/conjkit_orbital" "$HANDOFF" "$fixtures" "$b/confirm.json" --confirm
python3 -B validation/orbital.py "$b/conjkit_orbital" "$HANDOFF" "$fixtures" "$b/focus.json" --focus
python3 -B validation/orbital.py "$b/conjkit_orbital" "$HANDOFF" "$fixtures" "$b/cohort.json" --precision-cap 20000000
```

With both external variables set, the plane target writes both corpora
under `build/check/evidence`. The [orbital worker](orbital.cpp) reads the
provider bytes from standard input. Automatic selection uses the default
[velocity covariance checks](../docs/multistep.md). The forced run accepts
zero position–velocity cross blocks while retaining the check for three
zero velocity variances on either object. The [trace profiles](native_trace.md)
record these comparisons separately. The [workbook comparator](orbital.py)
runs `--trials` draws per row. The `--focus` option uses separate seeds
for the three [fixed-size studies](../docs/coverage.md#monte-carlo-precision)
on rows 2, 3 and 26.

A nonzero exit can indicate numerical disagreement, insufficient statistical
precision or a calculation error. Check each JSON file against the
[recorded results](../docs/coverage.md). The Octave probes execute pinned
MATLAB code from a trusted local Git object database. The external plane,
uncertainty and Kepler comparisons decode the published fixtures directly.

`--confirm` selects 524,288 fresh draws per row. The [CARA proportion
test](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/Utils/AugmentedMath/binomial_prop_test.m#L82-L91)
adds one success and one failure to each sample and sums the adjusted
variance estimates. The [CARA unit test](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/UnitTests/PcMultiStepWithSDMC_UnitTest.m#L55-L75)
requires a two-sided p-value above 0.001. The precision test requires a
positive estimate with both central 99.99% confidence limits within 10%
of the estimate. Zero hits fail precision.

## Long Monte Carlo studies

Use the [independent summary audit](cohort_audit.md) to verify the
original decisions, interval brackets and unscored rows from an existing
53-case study without starting simulation workers.

The fixed design uses the archived point estimates only to size each
study for 2,000 expected hits. Every trial contributes. No worker stops
early on a hit count. The `--precision-cap` option runs the cases that
fit the per-case budget and lists each deferred row with its original
cost.

The following command schedules **123,908,463,016 trials across 53 cases**
with seven workers. To resume a run, use the same verified inputs,
executable and output directory.

```sh
python3 -B validation/cohort.py "$b/conjkit_orbital" "$HANDOFF" "$fixtures" "$b/precision" --workers 7
```

Each batch uses up to 20 million trials and its own Philox key, starting
at `0x434A4B020000 + row` and increasing by 65,536 per batch. The 21 cases
that fit the cap above reuse the same draws. Keep one
coordinator per directory. Repeating the command verifies and reuses
finished batches. The executable digest, message digest, key, count and
raw output are bound in each checkpoint. A damaged record or different
binary causes an error. These local checksums detect accidental changes
and cannot authenticate an untrusted result.

The coordinator rejects missing or repeated batches and inconsistent
time windows. It computes central limits from the pooled integer totals.
`summary.json` records the planned counts, deferred cases, completed
studies and failures. Its top-level pass requires all 53 cases to meet
coverage, interval overlap, two-sample consistency and precision.
Analytical archive discrepancies remain in the separate orbital report.

## Plot the archived workbook and correlated count comparisons

The optional [figure generator](operator_comparison.py) uses the same
plotting packages as the [viewer](../examples/encounter_view/README.md).
Provide the archived `comparison.csv` separately. The 141560e review file
has SHA-256 `c89984cd7bd22b5dbfaf9fbd74399be419a59dc66c9929e4565e78bfff786422`.

```sh
python3 -B validation/operator_comparison.py \
  --input "$COMPARISON_CSV" --out build/comparison-figures
```

The required columns are `row,run,actual,reference,relative,tolerance,passed,threshold_changes`.
There is one record per workbook row 2–54 for each of `plane`, `reduced`,
`integrated` and `selected`. Three more records use `correlated` for rows
52–54. Only those three relative differences are signed and have a blank
threshold count. The reader rechecks the numerical comparisons and
inclusive decision counts, rejects altered flags and requires a complete
roster. Source identity still requires a trusted digest.

The dashed reference in each workbook panel is one tolerance unit.
Read each strip against its own vertical scale. The right columns
separate numerical passes from decision changes. The lower panel
compares expected inward entries with CARA under GNU Octave. The
[verification ledger](../docs/verification/141560e.md) documents the
independent checks and unresolved comparisons. Rendering the CSV does
not rerun an engine or establish parity.
