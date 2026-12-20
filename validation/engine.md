<!-- @file engine.md
     @brief Collect independent external evidence and compare it with the native Pc2D calculation.
     @author Watson -->

# Independent engine capture

Use [GNU Octave](#gnu-octave-comparison) to compare the native plane
calculation, CDM decoder and method selector with CARA offline. In the
[recorded run](../docs/verification.md#full-octave-comparison), all 424
automatic threshold decisions agreed. The selected values met tolerance
on 30/53 cases with density correlation enabled and 32/53 with it disabled.
The [strict Pc2D check](release.md) separately requires a MATLAB capture.

The [capture launcher](capture.py) executes code from the
[pinned CARA repository](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd).
Only run trusted sources in a clean engine environment. The launcher
provides no isolation from operating system access.

## GNU Octave comparison

The comparison requires Python 3.9 or later, Git, a C++23 compiler,
CMake, GNU Make, `octave-cli` and `mkoctfile`. Use matching Octave tools
at version 11.1 or later. The recorded run used 11.3.0. The installed C++
library has no Octave dependency.

Supply the original handoff directory, the pinned CARA checkout with the
53 CDMs and the [datatypes 1.6.3 source archive](https://github.com/pr0m1th3as/datatypes/releases/download/release-1.6.3/datatypes-1.6.3.tar.gz)
listed by [GNU Octave](https://gnu-octave.github.io/packages/datatypes/).
Set the three absolute paths below. Use a private build directory because
the captured files include original message bytes.

```sh
export HANDOFF=/path/to/COLA_Cpp23_Handoff
export CARA=/path/to/CARA_Analysis_Tools
export CONJKIT_OCTAVE_DATATYPES=/path/to/datatypes-1.6.3.tar.gz
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S . -B build/validation -DCMAKE_BUILD_TYPE=Release -DCONJKIT_VALIDATION=ON
cmake --build build/validation --parallel 1 --target conjkit_verify_numerics conjkit_verify_planes
cmake --build build/validation --parallel 1 --target conjkit_verify_selector_planes
cmake --build build/validation --parallel 1 --target conjkit_verify_octave
```

The first three targets check independent mathematics. The selector
check reads the original density sensitivities and scores both automatic
plane calculations at 10⁻¹² relative tolerance. It writes
`build/validation/evidence/selector-planes.json` and requires no external
engine. The last target compares both Octave profiles. A numerical
disagreement fails the build target even if every engine call returned.
Inspect `summary.json`, `native-plane.json` and `native-full.json`
in the printed `build/validation/evidence/octave-*` directory. The comparison
uses the [same tolerances and exit codes](native_trace.md) as the native
trace checker. A build tool may translate the comparison's exit code.

To repeat only the C++ comparisons, retain the original `plane` and `full`
directories together and supply their parent. The target verifies both
captures and writes fresh reports in a new directory. This path does not
invoke Octave or build its modules. The optional [Hall checks](hall_geometry.md)
use NumPy to replay every correlated 3D rate and integrate nonlinear
crossings independently from the original messages.

```sh
unset CONJKIT_OCTAVE_DATATYPES
export CONJKIT_OCTAVE_STUDY=/path/to/original/octave-directory
cmake --build build/validation --parallel 1 --target conjkit_verify_octave
```

For a fresh full capture, the launcher verifies the archive SHA-256
`08ef9fedda2e637108e92d654c9cc2ede19e595a633c230804eb39c987291b87`
before extraction. It compiles only `__datetime__.oct` and `__ldml__.oct`
in temporary storage. A local [text helper](octave/strlength.m) accepts
only the pinned covariance error message at its original call site.
The launcher records the package, helper and compiled module hashes
separately from the unmodified NASA sources. Nothing is installed globally.
For the full capture alone, use `capture.py --engine octave --mode full`
with `--octave-datatypes "$CONJKIT_OCTAVE_DATATYPES"` and the handoff,
checkout and output arguments shown below. The MATLAB-specific comparison
remains separate.

## Capture the reference plane

Build [the optional driver](candidate.md) and set `CONJKIT_CANDIDATE` to
its path. Set `HANDOFF` to the original reference bundle, `CARA` to the
external checkout and `OUT` to a private output directory. Use fresh
paths for each capture and run from the repository root.

The commands below require MATLAB. A change to the shared driver changes
the digest used to verify each capture. Keep previous captures with their
original validation revision.

With the optional MISS_HIT parser on the command path, run
`python3 -B -m unittest -v validation.test_capture.Capture.test_matlab_syntax`
to check the MATLAB syntax of the shared driver, including the Octave
branch. This test does not execute MATLAB.

```sh
mkdir -p "$OUT"
fixtures="$CARA/DataFiles/PcTestCaseCDMs"
python3 -B validation/capture.py --engine matlab --mode plane \
    --handoff "$HANDOFF" --cara "$CARA" --output "$OUT/matlab-plane" \
    > "$OUT/matlab-plane.json"
```

The launcher verifies both handoff digests, the workbook and all 53
message hashes. It reads case IDs and worksheet numbers from the archived
index and stages the original CDMs in a temporary directory. It uses local
Git objects at the pinned revision to stage MATLAB sources, excluding
unit tests. It disables replacement objects and network transport. Files
present in a sparse checkout must agree with the pinned source bytes.
Missing local objects require a complete local copy of those sources.

The engine reads the CDMs independently of the Python decoder. In plane
mode, `read_cdm` reads the EME2000 states. The driver converts kilometers
and kilometers per second to SI, assembles each object's six-dimensional
RTN covariance and invokes `RIC2ECI` at the nominal epoch. `PcCircle`
evaluates both the nominal positions and the positions returned by
`FindNearbyCA`. The covariances stay at the nominal epoch. This comparison
assumes independent errors and uses a forced circular region.

## Compare the native result

Use the complete capture directory from the preceding step. The
[release validator](release.md) runs the native calculation on the same
verified inputs and compares the adjusted disk probabilities.

```sh
python3 -B validation/release.py --driver "$CONJKIT_CANDIDATE" \
    --handoff "$HANDOFF" --fixtures "$fixtures" \
    --capture "$OUT/matlab-plane" --output "$OUT/checks" \
    > "$OUT/validation.json"
```

Inspect `checks.matlab_adjusted` for numerical differences and threshold
decisions. Validation checks the capture's decoded inputs, runtime, source
and driver digests, call statuses and per-case artifacts. The native
calculation has its own geometry and integration algorithm. Agreement
on disk probabilities alone cannot establish identical intermediate
values, branch choices or behavior on other encounters.

Octave can provide an additional independent diagnostic. Capture it in
a separate directory and add `--octave-capture "$OUT/octave-plane"` to
the validator command. Check `checks.octave` first. Any difference in
decoded input bits blocks `checks.octave_adjusted`. The [trace comparison](native_trace.md#all-case-error-budget)
records the differences on seven rows of the SI study.

```sh
python3 -B validation/capture.py --engine octave --mode plane \
    --handoff "$HANDOFF" --cara "$CARA" --output "$OUT/octave-plane" \
    > "$OUT/octave-plane.json"
```

## Capture integrity and limitations

Keep the capture directory private. Its MAT files contain original
message bytes. Preserve the complete directory to verify the following
records together.

| Artifact | Contents |
| --- | --- |
| `sources.json` | Staged file digests, Git revision, driver and fixture pins |
| `runtime.txt`, `environment.mat` | Runtime version, platform, BLAS and other engine details |
| `calls.txt`, `engine.log` | Call statuses, available method names or exceptions and process output |
| `<id>.mat`, `<id>.tsv` | Original CDM and result structures in MAT, binary64 and logical fields in TSV |
| `pc.csv` | External plane results at both epochs for a plane capture |
| `capture.json` | Case identities, call outcomes and trace and MAT digests |

The plane trace includes the returned covariance flags. The
`eigenFallback` field is inferred from the pinned eigensolver's branch
predicate. A matching digest establishes file consistency. The source of
a supplied capture still needs independent verification. Preserve runtime
and numerical library details for each run because they can change
binary64 rounding. A spreadsheet alone cannot document these choices.

## Full analytic capture

The full study compares two external method selector traces. Set
`OTHER_FULL_TRACES` to a second directory with independent full traces.
To compare a capture with C++, use the [native trace checker](native_trace.md).

```sh
python3 -B validation/capture.py --engine matlab --mode full \
    --handoff "$HANDOFF" --cara "$CARA" --output "$OUT/full" \
    > "$OUT/full.json"
python3 -B validation/compare.py trace-set --handoff "$HANDOFF" \
    --fixtures "$fixtures" "$OUT/full" "$OTHER_FULL_TRACES" \
    > "$OUT/full-diff.json"
```

The driver calls `ConjDecoder`, then `PcMultiStep` with the decoded
parameters and again with covariance cross-correlation disabled. The
independent call to `PcMultiStep_FromCDM` requests exactly three outputs
to force three analytic stages. It does not request SDMC. Numerical
and logical fields use the [binary trace schema](README.md#binary-capture-traces).
Inspect the MAT records separately for textual method names and
non-scalar structures. The native Pc2D study covers only the plane
calculation and cannot validate this complete selector.

Capture exit 0 means every requested operation returned. The trace
comparison requires exact agreement for exit 0 and returns 1 for any
difference. Both tools use 2 for invalid data, 3 for unavailable reference
inputs or engine and 4 for a failed driver, exception or dependent skipped
call. Preserve failed captures alongside successful ones when investigating
engine compatibility.
