<!-- @file release.md
     @brief Run the offline Pc2D numerical study and strict release checks.
     @author Watson -->

# Pc2D verification

The [recorded batch](#observed-results) met the numerical requirements
on 53 of 53 CDMs. The strict check exited with status 3 because no trusted
MATLAB capture was available.

The [validator](release.py) compares each native adjusted probability
with an independent disk projection and integration. The strict check
also requires MATLAB to decode identical inputs and agree on the adjusted
probabilities. Both checks apply only to these 53 cases. Neither confers
certification or maneuver authority.

Workbook and Octave comparisons are diagnostics. The [standalone workbook
comparison](README.md#adjusted-pc2d) returns a nonzero exit for a mismatch.

## Run with CMake

Use a top-level ground build, Python 3.9 or later and trusted local inputs.
The tools run offline. The handoff directory must contain the original
`experiments/replay/fixtures.sha256` and `experiments/evidence/replay.csv`.
Use the local CARA checkout at
`4d1d54e69f8c425084c6b9dba0ff76ed9201badd` with the original workbook and
53 CDMs under `DataFiles/PcTestCaseCDMs`.

```sh
export HANDOFF=/absolute/path/to/handoff
export CARA=/absolute/path/to/pinned/CARA
cmake -S . -B build/validation -DCMAKE_BUILD_TYPE=Release -DCONJKIT_VALIDATION=ON
cmake --build build/validation --target conjkit_verify_numerics
cmake --build build/validation --target conjkit_verify_release
```

Both targets build `conjkit_candidate` and create a new directory under
`build/validation/evidence` per run. The numerical target skips engine
execution. The release target attempts local MATLAB by default. To use a
trusted existing [plane capture](engine.md), set `CONJKIT_MATLAB_CAPTURE`
to its directory before invoking the release target. Setting
`CONJKIT_OCTAVE_CAPTURE` adds a diagnostic using an existing capture.
Octave cannot satisfy the MATLAB requirement. A nonzero validator exit
fails the corresponding build target.

## Run the validator directly

After building the [driver](candidate.md), run the following command from the
repository root. Adjust the executable path for multi-configuration generators.

```sh
python3 -B validation/release.py \
  --driver build/validation/conjkit_candidate \
  --handoff "$HANDOFF" --fixtures "$CARA/DataFiles/PcTestCaseCDMs" \
  --output build/validation/evidence --numerics-only
```

For the strict run, replace `--numerics-only` with `--cara "$CARA"` for
fresh MATLAB or `--capture "$CONJKIT_MATLAB_CAPTURE"` for a retained capture.
Optionally add `--octave-capture "$CONJKIT_OCTAVE_CAPTURE"` to that run.
Omitting both MATLAB options in strict mode reports missing evidence.
The numerical scope rejects engine options.

## Requirements

Each required comparison must pass **53 of 53 cases** with relative error
at most `1e-12`. The final probability must also give the same 212 decisions
(`p >= threshold` for 53 cases at `1e-8`, `1e-7`, `1e-6` and `1e-4`). The
Decimal audit preserves the binary64 thresholds exactly. Missing, skipped,
invalid and failed cases cannot satisfy a required check.

| Report field | Meaning |
| --- | --- |
| `native_math`, `numerics` | Verified inputs, one successful native batch, unchanged driver and passing independent integration, projection and end-to-end checks. |
| `matlab` | Verified inputs, native batch and driver, valid MATLAB capture and agreement on adjusted probabilities. |
| `status` | Strict decision requiring both `numerics` and `matlab`. |
| `native_vs_workbook` | Diagnostic comparison against column J of the original workbook. |
| `checks.octave_adjusted` | Optional diagnostic comparison against independently captured adjusted Octave probabilities. |

The validator checks the pinned digests of the manifest, original workbook,
53 CDMs and archived replay. It reads the XLSX directly using the Python
standard library. Rows 2 through 54 must match the CDM identities in column
A and hard-body radii in E. Both reference columns in the archived replay
must equal the workbook values after binary64 decoding. Altering the
pinned inputs invalidates the study. The driver receives only the case
numbers and numerical inputs.

The independent calculation starts at the decoded binary64 SI inputs,
projects with 160-digit Decimal arithmetic, then evaluates disk moments at
90 and 125 digits with a convergence check and a 55-digit result. A second
moment evaluation on the native projected plane separates integration
error from the effect of the projection. These are numerical checks on
the given fixtures, without a rigorous bound for other inputs.

For an engine run the validator checks runtime metadata, every call,
the current capture script digest, the pinned map of 289 staged MATLAB
source hashes, per-case MAT and TSV digests, typed trace fields and CSV
agreement with the TSV. The 25 decoded binary64 inputs in each trace must
agree bit for bit with the inputs supplied to the native calculation.
The validator checks both recorded epochs and scores only the adjusted
external probability. A decoded input mismatch blocks that score. The
[trace comparison](native_trace.md#all-case-error-budget) instead records
the differences introduced by decoding.

The comparison reports differing bits in the final probability. It makes
no claim that intermediate geometry, branch decisions or automatic method
selection are equivalent. Checksums detect inconsistencies. They cannot
authenticate the origin of a supplied capture.

## Read the evidence

Open `report.json` in the printed `directory`. Use `requested_status` to
interpret the process exit for the selected `scope` and `required` checks.
The `status` field always describes the strict check. A `--numerics-only`
run can exit zero with `status` equal to `reference_unavailable`. Inspect
`missing` and `checks` for blocked operations and concurrent failures.
The `diagnostics` list identifies checks excluded from the decision.
The report always sets `certified` to false.

The Python exit codes are 0 for pass, 1 for disagreement, 2 for invalid
data or usage, 3 for unavailable references and 4 for computation failure.
When multiple checks fail, computation failures take precedence, followed
by invalid data, unavailable references and disagreements.

Each run retains per-check JSON, one `native.csv` with geometry and status,
and any generated engine evidence. The report records SHA-256 digests for
the driver, validation tools and generated artifacts. The printed JSON
also gives the digest of `report.json`. Keep these outputs private. Captures
can include original provider data.

## Observed results

In the [ground review](../docs/verification/ground_review.md#c10-final-comparison-inventory)
(Apple Clang 17, arm64, Release), all 53 results passed the mathematical
checks. The largest relative difference was 1.0042e-13. Against the
workbook, 3/53 met the same tolerance and all 53 [agreed at 1e-6](../docs/coverage.md#agreement-with-the-cara-workbook),
with a largest relative difference of 1.5202e-8. Both comparisons matched
all 212 threshold decisions. The strict run exited with status 3 because
MATLAB was unavailable.

On 49 rows the two inclusive relative tolerance intervals are disjoint.
For positive references `a <= b` this occurs when
`a * (1 + 1e-12) < b * (1 - 1e-12)`. The validator compares exact rational
endpoints for the computed Decimal and workbook values. See
`checks.native_decimal.incompatible_rows` for the list.
