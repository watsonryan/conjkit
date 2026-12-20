<!--
@file Conjkit_Implementation_Plan.md
@brief Dependency checklist and evidence ledger for the ground implementation review.
@author Watson
-->

# Ground implementation review

Six installed regressions failed on the original build even though
all 43 host tests passed. After the fixes, the six regressions and
two additional observations ran successfully. The [141560e checklist](Conjkit_Implementation_Plan_141560e.md)
and [case ledger](verification/141560e.md) cover the subsequent review.

This review used `96d61b573ec877ddb4a2ac4b72be08ae419d33b8` and
CARA `4d1d54e69f8c425084c6b9dba0ff76ed9201badd`. The December 18 plan
has SHA-256 `351636e6436a33fcfe9ad97b21c5365e2ef86b3841363bc5f18cfcda49beb099`.

The private evidence root is `build/evidence/96d61b5-20261218T1749/`.
`RUN` refers to `closure/candidate/conjkit-check.jwmHTlTC/` there.
For the original macOS arm64 Release build with Apple Clang 17, see
`initial/pristine/{proposed,observe}.{log,xml}`. The installed rerun is
in `closure/C11/installed.log`.

## Failure-to-test map

| External case | Original installed build | In-tree assertion and required behavior |
| --- | --- | --- |
| proxy | 5 m gave 9.643749239817947 × 10⁻²¹ and skipped sampling | C02, multistep saturation, retain high probability and attempt sampling |
| external | 0/1 replaced 0.117503 with zero and cleared review at upper95 = 0.95 | C03, multistep and BFMC, preserve review |
| flow | 0.479738171886 vs occupancy increase 0.538061849452 | C06, ephemeris_pc ballistic, require all six complete grids |
| xml | Scale 3 on object 1 instead of 2 | C04, products XML comment ownership, preserve segment |
| oem | 26 outside cells, both invalid tails treated as available | C05, ephemeris provider profiles, retain 10/3 s crossing and both gaps |
| split | Both translated cases lost the hit and marked 2/2 outside | C08, dispersion translated contacts, retain the 2 s boundary |
| orbit | Linear misses 7,310.69 and 1,480.11 m, zero indexed survivors | C07, bounded Kepler search, confirm 119.9 s visit |
| labels | Wide association, premature action and extra plan all accepted | C09, strict audit, reject all three |

## Evidence ledger

| ID | Prerequisite | Test or evidence | State |
| --- | --- | --- | --- |
| C00 | Baseline | 4747fef, pristine A0–A5 under `baseline/conjkit-check.J1uDETpW/` | Verified |
| C01 | C00 | `C01/tree` 4116dfff, `run.bash`, `staged.log`, `reporting.log` | Verified |
| C02 | C01 | 757cf15 and `C02/tree` 8a52192e, `run.bash`, `staged.log` | Verified |
| C03 | C01 | `C03/tree` dd2abc38, `run.bash`, `staged.log`, `applicability.bash`, `limits/final.bash` | Verified |
| C04 | C00 | `C04/change.patch`, baseline and candidate scripts and logs, analysis + io | Verified |
| C05 | C00 | b3f7b15 and aa36545, `C05/joint.log`, `C06/staged.log`, 207 shared consumer checks | Verified |
| C06 | C05 | c0d76fb, `C06/replay.bash`, `C06/mutations.log`, `recheck/C06/guards/corrected/` and `recheck/C06/guards/replay-final.log` | Verified |
| C07 | C05 | `C07/revision.patch`, `verify.bash`, `orbit_oracle.json`, `mutations.log` | Verified |
| C08 | C07 | `C08/tree` 67012202, `run.bash`, `split.log`, `confirm.log`, `mutations.log` | Verified |
| C09 | C01, C08 for integration | a13d792, `C09/stress.log`, `C11/ground/staged.log`, `recheck/C11/ground-review/fix/installed.log` | Verified |
| C10 | C00, repeat after C02–C08 | a9afb77, `american-english/C10/final/`, `C10/precision/stopped/` and `C10/octave-numeric/README.md`. See individual claims | Blocked |
| C10 math | C00, C02–C08 | 1,448/1,448 region comparisons and 53/53 independent disk calculations | Verified |
| C10 sampling audit | C03 | `C10/precision/stopped/`, 51 completed cases rescored, 102 endpoints checked | Verified |
| C10 capture driver | C10 math | [MATLAB syntax and Hall diagnostic replay](#c10-capture-driver-recheck) | Verified within stated scope |
| C10 Octave | C10 capture driver | [53 complete CDM captures and independent replay](#c10-gnu-octave-workflow) | Execution verified, numerical differences remain |
| C10 density | C10 math | [106 automatic planes and nine local Hall integrals](#density-precision-window-endpoints-and-packaging) | Verified on the stated inputs |
| C10 correlated 3D | C10 density | [Full rate replay and direct nonlinear crossings](#correlated-3d-investigation) | Cause resolved, 3/3 independent checks, 1/3 CARA agreement |
| C10 fixed study | C03 | Row 45 failed archived point containment. Rows 41 and 42 unfinished | Blocked |
| C10 reference | C10 math | Published discrepancies and missing trusted MATLAB captures | Blocked |
| C11 | Applicable preceding items | 5290016, `american-english/` and 79cd1d6, `closure/C11/`. Claim-specific results below | Blocked |
| C11 code | C01–C09, available C10 | `RUN/proposed.log`, `RUN/observe.log`, `closure/C11/installed.log`, `closure/C11/matrix.log` | Verified |
| C11 distribution | C11 code | [Component checks, embedded build, installed examples and standalone headers](#density-precision-window-endpoints-and-packaging) | Verified locally |
| C11 spelling | C11 code | 5290016, `american-english/verify.log`, `results.log`, `C11/mapped.log` and `C11/matrix.log` | Verified |
| C11 restricted | C00 | `closure/C11/matrix-logs/`, `RUN/flight.log`, `closure/C11/linux.log` | Verified |
| C11 reference | C10 | Missing trusted captures, archived and exact branch disagreements | Blocked |
| C11 operations | C11 code | Missing qualification histories, outage and timing data, independent physical model and authority | Blocked |
| C11 flight | C11 restricted | Target hardware, compiler, FP settings, budget, HIL cases and flight review unavailable | Blocked |

### C10 final comparison inventory

`closure/C10/final/commands.txt` records the full commands, and
`exits.txt` the original exits. The `.out`, `.err` and `.exit` files
use the names below. Every declared case is retained. Unsupported inputs
and calculation errors count as failures in the corresponding published
comparison. See the [method inventory](coverage.md) for model assumptions.

| Test or file | Result | Exit or scope |
| --- | --- | --- |
| `RUN/planes.log` | 1,448/1,448 over 53 CDMs and 128 synthetic inputs | 10⁻¹² relative |
| `precision` | Native disk 53/53, max relative error 1.00415 × 10⁻¹³. Zero flips | 0 for mathematical checks |
| `RUN/strict.json` | Adjusted disk 3/53, 0 identical, 49 incompatible tolerance intervals. Worst row 46 at 1.52016 × 10⁻⁸ | 3, trusted engine missing |
| `RUN/orbital.json` | Plane 3/53, reduction 52/53, integration 53/53, selected 32/53 | 1 |
| `RUN/thresholds.csv` | Selected 212/212, forced 633/636. Row 52 moved up at 10⁻⁸, 10⁻⁷ and 10⁻⁶ on the reduction only | Disagreement retained |
| `physical-cuts`, `peak` | 68/68 nearby radii and the competing row 52 peaks verified | 0 each |
| `alfano`, `all-planes` | 33/33 and 49/63. Three unsupported, five errors, six mismatches | 0, 1 |
| `geometry-independent`, `geometry-published` | 17/17 and one correct rejection. Published 15/34 and no fully matching cases | 0, 1 |
| `ephemeris-refined`, `ephemeris-published` | 6/6 independently integrated source rates. Published 0/6 | 0, 1 |
| `uncertainty`, `kepler`, `simulation` | 79/79, 8/8 and a perturbed checkpoint with step halving | 0 each |
| `credibility` | 64/64 each in 2D and 3D plus the sampled peak on retry | 2 on timeout, then 0 |
| `native-matlab-plane`, `native-matlab-full` | No trusted reference for either mode on 53 inputs | 3 each |
| `native-octave-plane`, `native-octave-full` | 3/53 adjusted, 1/53 raw. Full wrapper cannot decode the dates | 1, 4 |
| `confirm` | 31,359 hits in 27,787,264 trials, 53/53 two-sample checks and 5/53 precision | 1 for the retained combined comparison |

The initial Octave ephemeris and credibility probes timed out. All six
independent ephemeris checks eventually completed. `closure/C10/retry.bash`
used one BLAS thread and kept the solver, timeout, controls and tolerances.
The files in `closure/C10/retry/` match the earlier successful output byte for byte.

`closure/C10/direct.log` records byte-identical full native traces on all
53 direct diagnostic cases. `closure/C10/independent.log` compares the
524,288-trial confirmation stream with the first post-review calculation.
Fourteen confidence endpoints changed by one binary64 step, including
nine outward moves. All other fields, including study windows, raw counts,
review, methods, flags and statistical decisions, agreed.

### American English recheck

The [source migration](ground.md#migration) at `5290016` renamed
`MissMeters`, `ProviderObservation::canceled` and `audit::Trigger::canceled`.
The legacy consumer required a compile-time name mapping. Its 31 probes
and four paired controls matched the original output byte for byte.
See `american-english/C11/mapped.log`. The 68-file manifest digest is
`c56f5972223a83916f57a9b3d1b02bdc17ec9d771538122f1ccfb5a0682984e4`.

The [planar comparison](coverage.md#planar-comparison) passed all
1,448 checks under Python 3.9.6 and 3.12.16. The same seed gave
identical directions but 172 different vector lengths before normalization.
See `american-english/interpreters.log`.

### Stopped study inventory

The original run stopped December 19, 2026. The immutable inventory under
`C10/precision/stopped/` contains 5,281 of 6,224 planned batches.
Run `python3 -B "$BASE/C10/precision/stopped/inventory.py"` with `BASE`
set to the private evidence root and the original C00 inputs exported.
Verify the root with `shasum -a 256 -c SHA256SUMS`.

| Row | Saved trials | Planned | Disposition |
|---|---:|---:|---|
| 41 | 17,880,000,000 | 18,140,589,570 | 14 batches missing, unscored |
| 42 | 0 | 18,561,484,919 | 929 batches missing, unscored |
| 45 | 13,355,592,655 | 13,355,592,655 | Archived point outside central 99.99% interval |

The [fixed study](coverage.md#monte-carlo-precision) scored 51 rows.
Rescoring moved 17 of 102 endpoints by one floating-point step across
16 cases and changed no decisions. See `current-tails.log` and
`frozen-tails.log`. A separate replay matched the 52 available first
batches. No repeat contributed to the pooled counts. See
`closure/C10/transfer.log` and the [checkpoint audit](../validation/cohort_audit.md).

### C10 capture driver recheck

`build/matlab-reference.YCluJx0c/commands.sh` records the syntax fix
against `b9a23a0`. The validation patch has SHA-256
`d669a07850cdda2afe7d1e43cd48a81018d19d25357a9fffb378c9793ce9c821`.
A verified MATLAB capture remains unavailable.

### C10 GNU Octave workflow

See [capture instructions](../validation/engine.md#gnu-octave-comparison)
and [results](verification.md#full-octave-comparison).
`build/octave-check.Ox7AtFlm/commands.txt` records the invocations.
The 366-entry manifest digest is
`c7d7d5540e6ed9726fd1aef151005f596a4a182bdade6054c3ed109be521bf74`.

### Density precision, window endpoints and packaging

The December 19, 2026 recheck used revision
`167329e444bdcbc16766eae8a84207718600a707`. The private directory
`build/completion.QqtptvKu/` contains the commands, tests and comparisons.
Here `RUN` denotes its `conjkit-check.lC9xn1XL/` subdirectory. The 263
evidence entries in `SHA256SUMS` verified in `manifest.log`. The manifest
SHA-256 is `2bbbf40af647d0fb00aeaf8a95c8535f9f944de090fd94dcd65597e031b29036`.
The earlier Hall and installation reproductions have separate inventories.

The [selector comparison](verification.md#density-correlation-and-plane-accuracy)
covers both density settings. The last-cell return regression at
`7edb337` raised the expected count from 0.117503100856 to 0.152764282052,
matching the wider window. See `build/final-hall-review/{red,green}.log`.

Revision `167329e` also checked installed components, all 48 public
headers in isolation and a parent project with its own test target.
See `build/portable-check-final/{embedded,header-standalone}.log`.

### Correlated 3D investigation

The 19 December 2026 recheck used `dc2a175` as the baseline and
`2226b36` for the new regressions. The private evidence directory is
`build/hall-correlation.XW9rjXga/`. See the [numerical disposition](verification.md#correlated-3d-counts)
and [reproduction steps](../validation/hall_geometry.md).

The 735-epoch replay reproduced the two discrepancies. The [direct
comparison](verification.md#correlated-3d-counts) retains the joint model.

### Viewer evidence

`build/event-plots.uhEU9XEw/` and `build/encounter-view/` contain the
106 selector comparisons for [the viewer](../examples/encounter_view/README.md).
`build/operators.OJFYbhHV/` covers receipt cutoffs, the 60 trial
alternatives and publication checks. See the [later figure review](verification/141560e.md#operator-and-publication-figures).

The full record at `5232ffd` includes intermediate builds, commands,
and artifact hashes. From a checkout with that history, retrieve it with
`git show 5232ffd:docs/Conjkit_Implementation_Plan.md`.
Its SHA-256 is `61c01e4537a8056cbc9cfb125ba8e1ea1f29dc73b76938839111230f1c758035`.
