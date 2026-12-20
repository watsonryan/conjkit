<!--
@file Conjkit_Implementation_Plan_141560e.md
@brief Implementation and verification checklist for the 141560e engineering review.
@author Watson
-->

# Review checklist for 141560e

The [case ledger](verification/141560e.md#r13--evidence-by-acceptance-case)
records 56 passes and two failures across 58 named cases, with commands,
builds and hashes. Seven checklist items remain open. The criteria
below retain the original test values and tolerances.
Use the [study guide](study.md) to run the synthetic cases,
the [method inventory](method_inventory.md) for dispatch support and
[validation instructions](../validation/README.md) for external data.

## Open checks

- [ ] Assert the exact failure reason, affected IDs, preserved successful rows and prohibited outcomes. A crash, a generic rejection or an empty result cannot satisfy a negative test.
- [ ] Run the neighboring valid case and at least one adversarial mutation. Show that removing the relevant new check makes the regression fail. Retain that evidence without committing the mutation.

Four R00 items require the original harness. The remaining R11 item,
`parity.runtime`, covers external numerical agreement. The row 45
regression passes when it correctly reports the failed reference check.
The pilot supplies no historical counts for rows 41 and 42.

## R00 · Original harness

The reviewed source ZIP is `Conjkit-GPT-Review-141560e.zip`, SHA-256 `56ec775912b21381cae4ac62c07056fc5ebd27fa2f813b5670f0ac2b6e6613d4`. The external test ZIP is `Conjkit_141560e_Checks.zip`, SHA-256 `782a8ab49d181bcc8ef545cd0656c6603059498255fce9d291823b8dac24adf6`. The review is `Conjkit_141560e_Review.md`. The original source ZIP has 394 listed files. These are baseline inputs. If the external kit is unavailable, implement the numerical and physical fixtures from this document. Keep the external compatibility check open until it is actually run.

- [ ] Build in fresh directories. Set `BASE` to the absolute path of the extracted `Conjkit-GPT-Review/conjkit` directory, `KIT` to the extracted checks directory and `SRC` to the working repository. Keep the first two read-only. The reviewed platform used GCC 14.2, CMake 4.5.1 and Python 3.12.16. Use a C++23 compiler with `std::expected`, CMake ≥3.23 and Python ≥3.9. On macOS substitute `shasum -a 256 -c` for `sha256sum -c`.
- [ ] Run `sphere_checks` and `plane_boundary` as positive controls. Convert `review`, `aliasing` and `external_scope` from observations to asserted tests in R03/R06. External output alone does not verify their correction.
- [ ] Run `python3 -B "$KIT/checks/probe_ground.py" --source "$BASE" --prefix "$B/base-prefix" --bench`. This script returns success for the old behavior. Port its cases to the candidate suite with the corrected expectations.
- [ ] If the original harness stops compiling after a deliberate API change, preserve an immutable copy. Add an owner-reviewed port using equivalent stimuli and stronger assertions. Keep a mapping from each original assertion to its replacement. A compilation failure is a failed compatibility check.

Set `BASE` and `KIT` as above to rerun the original probes. Run this from a clean checkout.

```bash
# Bash, single-configuration builds. Set BASE and KIT to the two extracted directories.
set -euo pipefail
: "$BASE" "$KIT"
test -f "$BASE/examples/ground_cases.hpp"
test -f "$KIT/checks/check_baseline.py"
B="$(mktemp -d)"
export B
printf 'Evidence directory %s\n' "$B"
(cd "$BASE/.." && sha256sum -c SHA256SUMS) > "$B/source.sha.log"
(cd "$KIT" && sha256sum -c SHA256SUMS) > "$B/kit.sha.log"
cmake -S "$BASE" -B "$B/base" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_LIBDIR=lib -DCONJKIT_VALIDATION=ON
cmake --build "$B/base" --parallel 5
ctest --test-dir "$B/base" --no-tests=error --output-on-failure \
  --output-junit "$B/host.xml"
cmake --install "$B/base" --prefix "$B/base-prefix"
cmake -S "$BASE/../review/background/Conjkit_Regression_Tests" -B "$B/prior" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$B/base-prefix"
cmake --build "$B/prior" --parallel 4
ctest --test-dir "$B/prior" --no-tests=error --output-on-failure \
  --output-junit "$B/prior.xml"
cmake -S "$KIT" -B "$B/probes" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$B/base-prefix" -DCONJKIT_SRC="$BASE"
cmake --build "$B/probes" --parallel 4
status=0
ctest --test-dir "$B/probes" -V --no-tests=error \
  --output-junit "$B/baseline.xml" > "$B/baseline.log" 2>&1 || status=$?
test "$status" -eq 8
python3 -B "$KIT/checks/check_baseline.py" "$B/baseline.xml"
```

Only this frozen baseline command expects CTest status 8. Inspect JUnit and the output tokens. Never use `WILL_FAIL` or continue-on-error as remediation. If the exact source or kit is missing, record that reproduction as blocked, build the current tree and implement the fixtures below independently.

## R01 · Physical continuity

Validate each object's uncertainty before summing relative covariance. Require the same conditioning history through an impulse. With $J$ the state jump Jacobian, $G$ the execution error mapping, $Q$ the error covariance and $C=\operatorname{Cov}(\delta x^-,\eta)$, validate the joint input covariance and the transition

$$
P^+=JP^-J^T+GQG^T+JCG^T+GC^TJ^T .
$$

| Test ID | Required behavior |
|---|---|
| `f1.position` | $x_A=t-5$ m, $x_B=0$, $t\in[0,6]$ s, radius 0.125 m. Split at 3 s from −2 to +2 m with $\Delta v=2^{-10}$ m/s and zero error. Require a typed position-discontinuity reason on A at 3 s. No complete `removed` result. Repeat with a 3 km instantaneous jump, unchanged velocity and 1 µm budget in the ground fixture. Zero jump succeeds. |
| `f1.limits` | Use a representable power-of-two allowance and relative coordinates near zero. Exercise the preceding binary64 value, equality and the next value. Accept within the documented inclusive bound. Reject just outside. Repeat at both window ends, with an unrelated object and after splitting a tile. |
| `f1.covariance` | Reproduce `KIT/checks/impulse_covariance.cpp` as specified below. Require `incompatible_position_covariance` or the corresponding specific typed status, no whole-window result and two inspectable sides when retained. The compatible control must return two segments, no missing cells and finite positive count. |
| `f1.jump_matrix` | In one position/velocity subspace use $P^-=\mathrm{diag}(4,1)$, $J=I$, $G=(0,1)^T$, $Q=1$, $C=(1,0.25)^T$. Require $P^+=[[4,1],[1,2.5]]$ in the corresponding SI blocks. Reject a changed position block and an impossible joint covariance. Exercise missing cross data separately from an explicit zero. |
| `f1.conditioning` | At one epoch feed a new OD solution with a different conditioning ID, identical numerical position and a new covariance. Per-side diagnostics may exist. Require different histories and no combined count. Repeat with missing one-sided covariance, a valid continuous join and an explicitly modeled finite burn. |

**Independent lower bound for `f1.covariance`.** At 0, 1, 2 s both objects move at 7,500 m/s in y. Their x separation is 10 m. The secondary z positions are 0.0001, 0, 0 m with a +0.0001 m/s velocity impulse at 1 s. Use independent errors, each $P_{vv}=5\times10^{-9}I$, $P_{vr}=0$, primary $P_{rr}=0.125I$ and secondary $P_{rr}=0.125I$ before the impulse and $99.875I$ after it. Radius is 1 m. Use the two sides at 1 s, sampled transport, maximum time step 0.25 s.

Every continuous path starting outside and ending inside has at least one inward entry. The minimum final density and maximum initial density over the ball give

$$
E[N_\mathrm{in}]\ge P(I_2)-P(I_0)\ge
\frac{4\pi}{3}\left[\phi(11;100)-\phi(9;0.25)\right]
=1.45234784688\times10^{-4},\quad
\phi(d;a)=(2\pi a)^{-3/2}e^{-d^2/(2a)} .
$$

Here $I_t$ is the occupancy event. The original result was $1.924221208\times10^{-8}$. Reject the invalid combination. Do not floor the number to the bound. In the control use $99.875I$ on both secondary sides. The reviewed count was $4.15398226624\times10^{-8}$. Use the original solver tolerance for that control. The independent test is the occupancy bound.

## R02 · Revision clocks and execution lineage

| Test ID | Required behavior |
|---|---|
| `f2.future` | In `examples/ground_cases.hpp:122–130` replace revision 3's creation from 2024-02-28 00:01:30 UTC to 2024-02-29 00:00:05, recompute its digest and retain the midnight cutoff. Reject the specific future revision even when the manifest asserts an earlier receipt. Original remains usable. |
| `f2.clock` | At cutoff −1 ns, equality and +1 ns, test both creation and receipt while satisfying the other ordering constraints. Reject creation after receipt and a required missing receipt. Admit future prediction support. At expiry −1 ns the evidence is current. Equality or later is stale. |
| `f2.replay` | Inject a cancellation after cutoff. Original replay digest remains unchanged. A new affected assessment records invalidation. Change B's revision but preserve its state. All dependent A–B and A′–B comparisons are invalidated. An unrelated A–C may be reused only with verified unchanged dependencies. |
| `f2.roles` | Supply the same proposal as candidate, dispersion and reconstruction with distinct labels but no role evidence. Require explicit invalid lineage. With measured execution lineage, identical coordinates alone do not cause rejection. Pre-execution mode needs no fabricated reconstruction. |

## R03 · Calculation scope and warnings

| Test ID | Stimulus | Required observations |
|---|---|---|
| `f3.hall` | Force the integral in `examples/ground_cases.hpp` as in `KIT/checks/forced.cpp` for both risk levels | Original request stays overlap [−10,+10] ms. Code 30 records inward entries over the actual Hall window, approximately ±11.5777 ms for the high case. Compare **both absolute endpoints** to the native stage independently within one ns of outward rounding. Keep $N_c\approx0.0516408$ with its actual strength. No independent enclosure inferred. |
| `f3.offset` | Translate a window by 2 ms without changing duration, then separately change only the predicate, domain ID or radius | Each alteration fails strict evidence matching. A same-duration interval is insufficient. Local plane, clipped support, code 35, substitution and external samples must report their own actual origin and domain. |
| `f3.initial` | Unit sphere, time-constant zero mean and random fixed offset $N(0,I_3)$, zero velocity | $N_c=0$ with nonzero overlap $P=\mathrm{erf}(1/\sqrt2)-\sqrt{2/\pi}e^{-1/2}\approx0.1987480431$. Entry evidence alone must never supply a zero overlap bound. |
| `f3.external` | Recreate `KIT/checks/external_scope.cpp` for events 42 and 43 with separate manifests | A diagnostic comparison can report both sources. Only the exact independently requested record is joinable. Alter a manifest while keeping the event equal and repeat. Reject mismatches before assessment. |
| `f6.reasons` | `KIT/checks/review.cpp` with plane 0.1, shared covariance warning, successful code 25 at $10^{-9}$ and automatic sample cut $10^{-7}$ | The warning survives as unresolved in native, exported and displayed status. Lower Pc cannot clear it. An engine relying on unusable covariance is skipped with reason. A separately applicable sample remains identifiable and cannot erase an unresolved common-input issue. |
| `f6.matrix` | Cross prevent/automatic/force against stage-specific limitation, common input failure, missing support, count-only request and saturation. For each try a successful, failed and underpowered successor | Assert attempted order, adopted stage, unresolved reasons and applicability from a checked-in table written independently of the selector. Include a plane-only limitation resolved by a valid successor. No perpetual review for fully resolved inputs. |

## R04 · Visit identity and closest approach

| Test ID | Required behavior |
|---|---|
| `f4.grid` | Reproduce `ground_edges` at 15 km/s, 5 m miss, 50 m screen, ±10 ms and 10/5 ms sample steps. The reviewed bracket grew from 1,222 to 20,000,000 ns. Require one confirmed visit, no work limit, and $-1000\le t_\mathrm{lo}\le0\le t_\mathrm{hi}\le1000$ ns relative to truth for both grids and both scan modes. |
| `f4.horizon` | At 250 m miss and 400 m screen use ±10, ±20, ±30, ±50 ms. The exact transitions are at $\pm\sqrt{400^2-250^2}/15000$ s. At ±30 and ±50 retain the single confirmed visit, localized crossings and tight TCA. With the complete independent support in the fixture, an otherwise eligible replay must not become unassessed solely because of exterior pruning or localized transitions. Remove that support and require an unresolved duty. Repeat the 270 m screen variant. |
| `f4.split` | For R01's continuous split at 3 s, zero Δv gives a repeated visit at 5 s. For $\Delta v=2^{-10}$ m/s use $t_\mathrm{min}=3+2048/1025$ s. Require one unambiguous shifted visit with a bracket enclosing the analytic answer. Insert an unrelated source split before the visit and repeat. |
| `f4.ambiguous` | Test a tangent, a near-tangent miss, plateau, two equal minima, two minima inside a single visit, exact impulse-time minimum, split/merge, reversed enumeration, missing support and exhausted work. Require all proven minima or a specific unresolved reason. No lost duty, guessed association or inferred removal across a gap. |
| `f4.integer` | Reproduce `KIT/checks/sphere_checks.cpp` with seed 141560, 2,048 cubics × 65 dyadic times × indexed/exhaustive = 266,240 probes. Every definite inside/outside and trend assertion must agree with the integer witness. Track unresolved counts and ensure the analytic cases remain provable. Add independent rotating-box and ellipsoid controls before extending this conclusion to them. |

## R05 · SI decoding and replay

| Test ID | Required behavior |
|---|---|
| `f5.units` | `7000.000002 km` and `7000000.002 m` must produce the same bits as the independently rounded SI decimal and both complete the valid replay. Previously they differed by $9.313225746154785\times10^{-10}$ m. Raw hashes can differ. Check equivalent velocity, squared and mixed units, exponents and both object orderings. |
| `f5.link` | A genuinely different coordinate, wrong frame, wrong epoch or different immutable revision may not pass exact replay merely because its residual is small. Check a declared independent-product association just below and above its residual limit. |
| `f5.corpus` | Emit one row for each changed decoded field, original and normalized SI bits, projection, selected stage, reason flags and all tested decisions. No unexplained changes or lost cases. Preserve previous XML scaling ownership tests. |

## R06 · Integration and threshold policy

For independently qualified $[L,U]$, test the mathematical comparison before applying workflow, currency or coverage checks. Set the same number $T$ for both limits only in this boundary test. Let $a$ and $b$ be the immediately preceding and following binary64 values.

| Evidence | Planning trigger $p\ge T$ | Post-maneuver requirement $p\le T$ |
|---|---|---|
| $[a,a]$ | No | Yes |
| $[T,T]$ | Yes | Yes |
| $[b,b]$ | Yes | No |
| $[a,T]$ | Unknown | Yes |
| $[T,b]$ | Yes | Unknown |
| $[a,b]$ | Unknown | Unknown |
| Missing, stale, wrong-scope, point only, proxy, count only or unqualified statistical interval | Unknown as a proved comparison | Unknown |

The planning comparator is yes for $L\ge T$ and no for $U<T$. The post comparator is yes for $U\le T$ and no for $L>T$. The two predicates answer different questions. A high local point may still trigger planning. No low point may suppress an alert or prove clearance.

| Test ID | Required behavior |
|---|---|
| `f7.alias` | Reproduce `KIT/checks/aliasing.cpp` with $X(t)=E+(2\cos(2\pi t/200),0,0)$ m, $E\sim N(0,I)$ fixed per realization, $R=1$ m over 800 s. A 400 s starting step yielded nine nodes, zero count and zero delta. Require refinement to resolve the case or an explicit lack of decision support. At 5 and 2.5 s require $N_c=2.812124826642$ within $5\times10^{-7}$ absolute, and $N_c\ge1.58998434479$. Check an offset grid too. Recompute the scalar integral using `KIT/checks/audit_assets.py`. |
| `f7.tails` | At 1,100 m plane miss, $\sigma=1100/\sqrt2$ m and radius 10 m, a 1 km screen excludes nominal geometry while the disk mass exceeds $2.985\times10^{-5}$ from area times minimum density. Require a risk calculation, proved probability exclusion or explicit gap. Sweep orbital tail cutoff through 12, a larger value and disabled. Introduce an omitted narrow secondary peak. A reported certified interval must contain the independent reference, otherwise no such qualification. |
| `f9.edges` | For $\sigma=10$ m and each cut, generate nine consecutive binary64 radii centered on $R=\sigma\sqrt{-2\log(1-T)}$ using high precision. Recompute $p=1-\exp(-R^2/(2\sigma^2))$ at the actual transmitted radius with ≥90 decimal digits. Compare disk, Elrod and Foster circle. Require 108/108 within $10^{-12}$ relative. Record raw classification flips independently. The reviewed counts were four versus exact and seven versus binary64-rounded references. Do not require those counts to persist after a numerical improvement. |
| `f9.policy` | Exercise all table cells at each cut. Flag every raw disagreement or straddling result. Require zero unjustified negative decisions, plus positive and negative controls that demonstrate a genuine applicable enclosure resolves correctly. Check exact zero, underflow, near-one saturation, singular and ill-conditioned covariance, near-zero relative speed, zero trial hits and missing support. |

## R07 · Supplied trajectories

For $u=t/(1\ \mathrm{ms})$ from 0 to 4 let $r_0=(7000000,7.5u,0)$ m. Use millisecond-spaced samples at integer $u$, exact derivatives in m/s and cubic Hermite interpolation.

| Product | Offset from $r_0$ in m | Extra x velocity in m/s |
|---|---|---:|
| A | $(0,0,0)$ | 0 |
| A′ | $(0,10,0)$ | 0 |
| B | $(12(u-1)(u-3),0,0)$ | $24000(u-2)$ |
| C | $(6(u-2),10,0)$ | 6000 |

A′ already includes its modeled pre-window change. For each object use an independent random constant position error $N(0,0.5I_3)$ m with zero velocity and cross covariance. Use sampled transport, no orbital truncation, 1 m combined hard-body radius and a **separate 5 m geometric sphere**. Use count-only interpretation. The centered transverse disk probability is $p=1-\exp(-1/2)=0.3934693402873666$. The axial endpoints of each monotonic passage are at least 12 m away. The missed endpoint tail is at most $2\Phi(-11)$ per centered passage. A transverse miss of 10 m gives at most $0.5\exp(-81/2)$ per passage.

| Required case | Confirmed visits | Analytic count target | Baseline C++ observation at 10 µs maximum step |
|---|---|---|---:|
| A–B | 2 at 1 and 3 ms | $2p$ | 0.786938682205199 |
| A–C | 0 | Less than $10^{-12}$ | 3.41364894623038e−20 |
| A′–B | 0 | Less than $10^{-12}$ | 6.82729789246076e−20 |
| A′–C | 1 at 2 ms | $p$ | 0.393469340287360 |

- [x] `study.transfer` · At 10 and 5 µs require four full-window results, four intervals per result, zero missing intervals, finite nonnegative counts within $10^{-6}$ absolute of the centered analytic targets, and below the stated limit for remote pairs. Require visits and minimum brackets containing the exact times. Require two removals and one introduction. Record the latter against C even though A–C had no original visit. No generator, new impulse, reconstruction or truth input may be called.
- [x] `study.repeat` · A–B traverses essentially the same random chord twice. The any-overlap probability is approximately $p$, while the expected entry count is approximately $2p$. Verify the count-only API emits no point Pc, no independent-passage union and no operational clearance. A diagnostic local plane comparison can only run at qualified minima.
- [x] `study.missing` · Remove all C covariance support in an interval, preserving the trajectory and explicitly preventing interpolation across the missing interval. Retain geometry and B results. Require an unavailable C interval, no whole-window C total and incomplete mandatory coverage. Repeat for a missing state knot beyond maximum spacing, an unknown frame, an expired product and an unsupported correlation model.
- [x] `study.multi` · Define B′ as B shifted by the same +10 m in y as A′. Exercise A/B, A′/B, A/B′ and A′/B′ plus their affected pairs with C. Both individual choices remove the A–B visits. Together they restore both visits. Reject a combined disposition assembled solely from the two individual reports. Simulate a canceled B′ and a changed baseline B.
- [x] `study.lifetime` · Release parser buffers immediately after preparation, execute twice with separate workspaces under sanitizers and multiple worker counts, and require identical normalized rows. Inject a sink write failure and require a non-success transaction without a finished run marker.

## R08 · Native adapters

- [x] `registry.coverage` · Require 34/34 native adapter contracts, both direct and through an installed case. For provider-backed methods supply at least one named test provider and reject an unknown one. A capability without a usable adapter stays visibly open. All 21 reference-only IDs must refuse native execution with the correct reason. `Pc2D_Hall` may not silently invoke `conjkit.hall.two_dimensional`.
- [x] `registry.order` · Request disk twice with an intervening Elrod call, two sampling requests with different seeds and a limited trial budget. Verify ordinals, exact options, counts and trial consumption even on a failed confidence calculation. Preserve a typed distinction among unknown name, wrong revision, unavailable reference, wrong input, invalid options and exhausted workload.

## R09 · YAML and saved runs

| Test | Mutation of a valid case | Expected result |
|---|---|---|
| `cli.input` | Replace the plane method by required `Pc2D_Hall` or a native Hall method lacking encounter inputs | Exit 2 with distinct `reference_only` and `wrong_input` diagnostics. No study is run. |
| `cli.frozen` | Change one source byte after its catalog hash was bound | Exit 3 and name the affected product. If input bytes change between preparation and execution, use the frozen copy or fail the run. |
| `cli.partial` | Keep valid trajectory support but remove C covariance over an interval as in R07 | Exit 4, retain geometry and B results, identify both affected C duties. No missing result may be encoded as numeric zero. |
| `cli.compare` | Compare the same run twice, then change only the scenario revision | First comparison has zero changed scientific rows. The second reports the changed dependency and any suppressed comparisons. Never pair rows by file order. |
| `cli.verify` | Perturb one frozen expected centered count by 0.01 with a $10^{-6}$ absolute acceptance limit in a separate test reference | Exit 5 with the exact case, requested quantity, observed value, expected value and tolerance. An absent required reference gives 3. |
| `cli.output` | Inject a disk-write failure before the completion marker | Exit 6 and no published complete directory. Retry in a new output path reproduces the same scientific digest. |
- [x] `cli.roundtrip` · Run both cases from two working directories and fresh installations. Compare native, CLI and Python-read normalized scientific rows exactly in the same build. Reorder mapping keys and change comments. Raw YAML hashes may change, numerical identity must not. Reorder method requests and verify output ordinals reflect the new order. Flip a bit in a published file and require verification failure.
- [x] `cli.failure` · Fail the writer mid-run and verify no finished directory appears. Preserve an existing output directory unchanged. Drop, duplicate and substitute one row, updating superficial totals in each mutation. Independent reconciliation must fail. Force each documented exit code and capture stdout and stderr separately.

## R10 · Viewer

| Test ID | Required behavior |
|---|---|
| `viewer.inventory` | Reproduce the archived noon and earlier reports with 16 and 12 visible receipts respectively. The noon case contains five events. Check all 183 coast/trial pair results by ID, lead and Δv. Retain their side of the $10^{-4}$ demo cut or document a scientifically justified change against the frozen comparison. |
| `viewer.transfer` | For the original demo preserve 60 trials, 24 target improvements below the cut, 14 introducing another crossing, 10 with all three below and eight also in the scheduling window. At −0.075 m/s and 4 h lead show TEST-2 near $1.23\times10^{-31}$ **and** TEST-11 near 0.181721. Cross-check R07's separate supplied case. |
| `viewer.time` | At the 17:15 UTC age limit on 28 February 2024 show the target as stale. Four all-below candidates retain schedule slack. At noon four of the eight review deadlines and all eight burns fall at or after expiry. Verify each label one ns before, at and after its own boundary. |
| `viewer.failure` | Recreate the zero-relative-speed mutation with provider Pc 0.2 in `KIT/checks/audit_assets.py`. Keep five events, provider Pc, local `unavailable` and an incomplete aggregate. Render with rate diagnostics disabled, present and failed. Selected numerical records and their hashes must be invariant. |

## R11 · External and statistical comparisons

[Comparison commands](../validation/README.md#reproduce-the-141560e-comparison) · [Checkpoint audit](../validation/cohort_audit.md)

- [x] `parity.row52` · Preserve workbook/native forced reduction $1.7979607002\times10^{-11}$ versus $1.3119236428\times10^{-6}$ at baseline, with flips at $10^{-8},10^{-7},10^{-6}$. Automatic code 35 uses about $1.3099446899\times10^{-6}$ versus $1.3094808172\times10^{-6}$. Regress the actual selection and applicability, including the threshold flags. A forced method cannot automatically override a qualified result.
- [x] `parity.error_budget` · Report raw inputs, decoded state, covariance transforms, projection, remedial changes, geometry, stage count, probability interpretation, adopted result and policy comparison side by side. Give absolute, relative and ULP differences where defined. Do not use an unexplained absolute floor to pass tiny probabilities. For a reference of $10^{-7}$, $10^{-12}$ relative means $10^{-19}$ absolute.
- [ ] `parity.runtime` · Build with `CONJKIT_VALIDATION=ON`. Run the free native checks first. When the pinned external corpus is available configure `-DCONJKIT_CDM_CORPUS="$CARA/DataFiles/PcTestCaseCDMs"`. Keep separate outputs per run. Check all 53 CDM digests and the workbook. Do not purchase MATLAB or wait for it to complete other tasks.
- [x] `mc.identity` · `python3 -B "$KIT/checks/audit_identity.py" "$BASE/.."` demonstrates that a self-consistent replacement of 41, 42 and 45 with row 2 can yield 53 passes in the old summary check. Port it to the new independent verifier. Require identity or plan mismatch for each substituted row. A legacy rescore without checkpoints may report arithmetic consistency only.
- [x] `mc.intervals` · Recompute all 102 original endpoints using the existing independent tail-bracket method and a second beta-quantile implementation. Check outward containment at the adjacent binary64 endpoints. Preserve marginal one-sided and central intervals as distinct data. The independent SciPy cross-check had worst relative discrepancy $1.38\times10^{-13}$. Log it separately from the outward-rounding gate.
- [x] `mc.row45` · Native $2205/13355592655$ versus archive $599/4000000000$. Require original central 99.99% interval approximately $[1.51771692,1.79210626]\times10^{-7}$ to exclude $1.4975\times10^{-7}$. Preserve the failure. The fixed-reference upper tail is about $3.37\times10^{-6}$ and the two-sample conditional diagnostic about 0.035. Neither diagnostic changes the original criterion or establishes bias by itself.
- [x] `mc.replication` · Before new large runs, freeze the model, independence assumptions, budgets, seed allocation, simultaneous confidence policy and stopping rule. Run small deterministic shards and compare serial, reversed and resumed counts exactly. For zero hits check the one-sided upper limit $1-\alpha^{1/n}$. At 95% confidence, 29,957,322 trials are required for a strict upper limit below $10^{-7}$, while one fewer fails. Never turn a zero-hit fraction alone into clearance.

## R12 · Fleet coverage and cost

| Test ID | Required behavior |
|---|---|
| `scale.preparation` | Repeat the 16/32/64/128-object, eight-interval, four-scenario test in `KIT/checks/probe_ground.py`. Compare original medians of 13.2/46.0/175.4/761.5 ms as context only. Assert one bind per preparation, no inventory rescan per lookup, and unchanged normalized scopes. |
| `scale.exact` | Across all seeded small catalogs compare exhaustive, indexed and tiled results. Require zero missed definite contacts, zero fabricated exclusions, exact coverage-set equality, matching risk disposition and no unaccounted duties. Explore asynchronous knots, impulses, rotating volumes, tile endpoint hits, repeated minima, support gaps and one absent covariance. |
| `scale.shards` | Shuffle and reverse completion, duplicate one successful result, inject a contradictory retry, remove one shard, supply a stale overlay and interrupt a join. Require the same canonical digest on successful retries, explicit failure on invalid or incomplete joins and zero completeness claims before reconciliation. |
| `scale.linear` | Re-run installed `replay_study --stress`. Confirm 4,096 objects, 8,386,560 pairs, 2,048 planted recoveries, no extras and rejection of the injected omission. Label this as one short linear workload. |
| `scale.orbital` | Exercise 4,000 objects over 72 hours at 120 s cadence with aligned and staggered epochs. For the aligned exhaustive population account for 7,998,000 pairs and 17,275,680,000 pair-slabs, including compressed exclusions. Repeat a single protected-object set with 3,999 pairs. Preflight memory first. Do not allocate the projected dense history. |

## R13 · Release decisions

| Claim | Evidence required |
|---|---|
| Research library and CLI | Physical and scope defects resolved or affected capability explicitly unavailable. All mandatory native regressions and controls pass. Public examples reproduce. External mismatches, coverage limits and unsupported adapters are visible. |
| All native approaches callable | All 34 baseline native identities have installed adapter tests. Each pinned reference stays identified separately. Any added identity must have equivalent coverage. |
| Numerical parity with a specified CARA implementation | Identify the engine, revision, input semantics, branch behavior, tested domain and tolerance. Require zero unresolved differences in the claimed scope. Bitwise equality requires a separate bitwise result. The baseline does not meet general parity. |
| Operational screening | Representative revision histories, independent reference outcomes, qualified uncertainty and exclusion models, current complete fleet evidence, actual workload limits, coordinated external screening, approved policy, shadow operation and review by the responsible authority. Remains open without these inputs. |
| Onboard use | Independently bounded implementation, target toolchain, timing, stack, memory, fault and hardware evidence for the chosen subset. A green host CLI does not satisfy this gate. |

The full record at `5232ffd` includes intermediate builds, commands,
and artifact hashes. From a checkout with that history, retrieve it with
`git show 5232ffd:docs/Conjkit_Implementation_Plan_141560e.md`.
Its SHA-256 is `f6c846fb8ca1199b3eb24ea915d5171c8d2fde18fe619a763f741681f4fa3e2b`.
