<!--
@file native_trace.md
@brief Offline native and reference trace comparison schema and limitations.
@author Watson
-->

# Comparing native and external analytical calls

The [trace checker](native_trace.py) compares Conjkit with CARA on 53
CDMs in either MATLAB or GNU Octave. Use `plane` for nominal and adjusted
disk probabilities. Use `full` for automatic selection in both density
settings and all three forced stages. A missing reference directory gives
exit status 3 and a report with the native observations.

[Build the validation drivers](README.md#orbital-and-region-studies) and
[capture](engine.md) one directory per engine and mode. Set `BUILD` to
the build directory and `PRIVATE` to a private directory for captures and
reports. The last command below isolates the row 52 reduction discrepancy.

```sh
python3 -B validation/compare.py native --driver "$BUILD/conjkit_orbital" \
  --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --handoff "$HANDOFF" \
  --engine matlab --mode full --reference "$PRIVATE/matlab-full" > "$PRIVATE/full.json"
python3 -B validation/compare.py native --driver "$BUILD/conjkit_orbital" \
  --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --handoff "$HANDOFF" \
  --engine octave --mode plane --reference "$PRIVATE/octave-plane" > "$PRIVATE/plane.json"
python3 -B validation/peak_reference.py "$CARA" "$BUILD/conjkit_orbital" > "$PRIVATE/peak.json"
```

The [GNU Octave workflow](engine.md#gnu-octave-comparison) runs both
modes with temporary date support. If the full decoder lacks `datetime`,
the report records the exception and skipped selector calls. Missing
observations stay unknown, including fields the wrapper never returns.

## Schema version conjkit-native-trace-1

The report identifies the engine, mode, pinned sources, driver and
scripts. It includes capture metadata, per-call summaries and 53 ordered
`records`. Each record gives the worksheet row, CDM ID, source digest and
`native`, `reference`, `decoded` and `checks` fields. The checker validates
file digests, operation order, log, return statuses and captured binary64
values. Runtime provenance depends on the operator and storage controls.

The native decoder records TAI nanoseconds under the study's 37 s UTC offset,
EME2000 position and velocity in SI, the RTN state covariance lower triangle,
inertial covariance, and inertial density responses. Vector labels are one-based.
Matrix values are flattened in row-major order with the plane capture limited to
the position block. The 25 input values are radius followed by each object's
state and six RTN position covariance terms. Signed and dimensional quantities
have bit comparisons without an imposed physical error allowance.

| Call | Native request |
| --- | --- |
| rawPlane | Independent errors, no shift before the plane projection |
| adjustedPlane | Fresh independent disk call with linear closest-approach offset |
| rawDefault | Automatic selector with the CDM density driver where both objects supply it |
| crossOff | Fresh automatic selector under independent errors |
| forcedThree | Independent errors, require reduction and integration, disable sampling |

`rawDefault` and `crossOff` use the [default velocity checks](../docs/multistep.md).
For either object, three zero velocity variances or nine zero position–velocity
covariances stop selection after the plane. The [trace driver](orbital_trace.hpp)
sets `VelocityCheck::diagonal` for `forcedThree` and the peak study. This
retains the variance check while allowing synthetic inputs with independent
position and velocity errors. Forcing a stage alone leaves both checks active.

Translation along the relative velocity leaves the exact projected mean
unchanged. Both native disk calls retain compensated geometry. For rows 8 and 46
the `projection` diagnostic maps engine axes into the native basis, compares
signed means and covariance and records a sequence of independently integrated
masses. It changes the translated positions first with the original RTN
rotation fixed, then the measured inertial covariance, projected geometry,
principal moments, and finally the engine quadrature result. Relative steps
are signed increments divided by the original independent mass. They depend on
the substitution order. The archived adjusted result has a separate comparison.

The `calls` array uses the order above within each mode. Each call records
the requested sequence, actual attempt order where available, stage results
in plane/reduced/integrated order, exact adopted code in tenths, review status
and selected probability. A native proxy is a separate diagnostic. Codes 11
and 15 cannot satisfy a plane adoption check. Stage statuses retain a failure
domain and discriminator, including pc.6 for positive underflow and pc.7 for
unsupported saturation. The hundreds, tens and units digits of `flags` indicate
inaccuracy, offset and duration, respectively. Stages record the raw
count, cap and conditional probability separately. Under `single_entry`,
a count greater than one has no probability interpretation.

Automatic engine records use `PcMethodNum` and `Nc2DInfo.Pcmethod` when
available. `PcMethodMax` identifies reached
stages in this sequential selector but cannot establish the measured order.
The three-output wrapper does not expose exact Hall variants, review or
adoption. These fields remain null. A returned Hall value of one gives
only a lower bound on the raw count. The comparator reads the selected
`PcUS` or `PcCP` and `Nc3DInfo.Nc` when available. A saturated value
without a raw observation leaves the count unknown. Method 36 or the
explicit `Use2DNcForLargeHBREstimate` marker identifies a reduction
substituted for the 3D integral, even when the reported code is 35.
The original integral then remains unknown. Unattempted NaN placeholders in
the capture are never numerical observations. Active nonfinite quantities,
duplicates, incomplete mode lists and malformed records are rejected.

Each comparison gives absolute error, relative error for nonzero references,
exact bits, bit equality, ULP distance and both decisions at each inclusive
cut (10⁻⁸, 10⁻⁷, 10⁻⁶ and 10⁻⁴). The [pinned test rules](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/UnitTests/PcMultiStep_UnitTest.m#L145-L207)
use relative tolerances of 1e-12 for the disk and 1e-3 for both Hall stages.
These tolerances do not bound physical errors. Each comparison reports pass,
fail, unknown or driver failure. Exit codes are 0 for a complete match in the
requested scope, 1 for a measured disagreement, 2 for invalid evidence, 3 for
unavailable evidence and 4 for unsuccessful operations.

A successful [row 52 diagnostic](peak_reference.py) reproduces the
discrepancy. Forcing the reduction changes the decisions at 10⁻⁸, 10⁻⁷
and 10⁻⁶. Both automatic calls select extended integration and agree at
all four cuts. The workbook reduction comparison still fails.

The diagnostic records automatic adoption, forced reduction, extended
integration and tighter time refinement, including sampled rates and
candidate peak brackets. The pinned Octave reference saves the exposed
curvilinear search samples for each refinement cap and the direct 3D
rate mesh. The original functions omit rejected iterates.

## Hall branch diagnostics

The [comparison profile](hall_branch.py) `cara-4d1d54e6-hall-5810-v1`
replays the [pinned branch predicates](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc2D_Hall.m#L1056-L1201)
on supplied reference diagnostics. It requires an observed 5,810-node
rule and sufficient convergence evidence. The pinned selector records the
reduction arguments in `out.Nc2DParams`. The replay reads
`out.Nc2DParams.deg_Lebedev` only. The downstream function can apply its
default after the selector records those arguments, so the field may be
absent. Neither a top-level request nor the 50-node native diagnostic
establishes the observed rule. Missing observations stay unknown. A predicted
code never fills an empty reference slot. The main comparison retains
the observed reduction method, the independently computed native method
and any 3.6 substitution as separate fields. Boundary tests run with
`python3 -B -m unittest validation.test_hall_branch validation.test_native_trace`.

## All-case error budget

The [recorded study](../docs/verification/141560e.md#r11--external-comparisons-and-fixed-trials)
found different decoded inputs on rows 5, 23, 34, 36, 44, 46 and 50.
It measured five successive changes for each of 106 disk calls (raw
and adjusted for each of 53 CDMs).

The [report](error_budget.py) includes the raw CDMs. Keep it private.
Set `ORBITAL` to the unsampled [SI replay](README.md#reproduce-the-141560e-comparison)
JSON file and `STUDY` to the [Octave output directory](engine.md#gnu-octave-comparison)
containing `summary.json` and both native reports. Use independently
retained SHA-256 digests of `summary.json` and `ORBITAL` for `SUMMARY_PIN`
and `ORBITAL_PIN`. If the study reused captures, add `--captures "$ORIGINAL"`
with the parent directory of `plane/` and `full/`.

```sh
python3 -B validation/error_budget.py --study "$STUDY" --sha256 "$SUMMARY_PIN" \
  --handoff "$HANDOFF" --fixtures "$CARA/DataFiles/PcTestCaseCDMs" \
  --orbital "$ORBITAL" --orbital-sha256 "$ORBITAL_PIN" --out "$PRIVATE/budget.json"
```

Each of the 53 records includes the raw source, decoded SI states, RTN
and transformed covariances, original and revised workbook comparisons,
native and engine calls, attempted stages, flags, search windows, counts,
probability interpretations, adopted estimates and all four policy cuts.
Missing fields stay unknown. Window diagnostics describe the intervals and
work reported by each algorithm. Their differences alone do not measure
the error in a probability. The `rawPlane` and `adjustedPlane` calls use
`pc::disk`, which requires a positive-definite covariance. The orbital
selector uses [PcCircle conditioning](../docs/pc.md#fixed-order-and-covariance-policy).
Separate engine fields record remediation and eigenvalue fallback where exposed.

The `ablation` section begins with an independent Decimal disk integral
from the SI inputs. It next isolates engine decoding, then replaces the
translation, covariance rotation, projection and principal-axis calculation
in sequence before comparing the final engine integral. The two disk requests
keep their own measured input positions. Signed differences in the common
physical basis avoid interpreting a reversed axis as a physical shift.
The `relative_steps` array divides signed changes by the original
independent mass. Each `step_changes` record gives the signed Decimal
change, its absolute magnitude and the magnitude relative to the preceding
term. This last quantity is undefined if the preceding term is zero. The
ULP distance uses values rounded to binary64. Positive underflow has no
rounded comparison. Stage increments depend on substitution order and
provide no error bound.

The report preserves all 212 worksheet comparisons. The run exits 1 when
the workbook or engine comparison fails even if the frozen discrepancy
matrix reproduces exactly. Invalid, missing and failed source evidence
has distinct exit codes 2, 3 and 4. Octave cannot certify MATLAB equivalence.
