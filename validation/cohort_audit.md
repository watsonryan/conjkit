<!-- @file cohort_audit.md
@brief Check fixed Monte Carlo decisions and distinguish two sampling assumptions.
@author Watson -->
# Audit a saved Monte Carlo study

The [stopped study](../docs/Conjkit_Implementation_Plan.md#stopped-study-inventory)
has **50 passes, one failure and two unscored rows**. On row 45 the archived
hit fraction fell below the native central 99.99% interval. Row 41 has
894 of 908 batches. Row 42 has none of 929. Only complete rows contribute
to the score.

The [audit](cohort_audit.py) recomputes the decisions from saved counts
without starting simulation workers. Set `STUDY` to the directory that
contains the 53-case `summary.json`. Use Python 3.9 or later with the
standard library.

```sh
python3 -B -m unittest validation.test_cohort_audit -v
python3 -B validation/cohort_audit.py "$STUDY/summary.json" > audit.json
```

The tests include row 45 and exhaustive small tables. Without the archive,
`scope` is `arithmetic_only` and `study_passed` is null. The legacy `passed`
field reports the decision from the submitted summary. For summaries that
identify the original driver, the tool also checks the plan and reference
rows against the [independent roster](expected_141560e.csv). A substituted
driver cannot establish the original campaign.

Exit 0 requires complete authenticated batches and all criteria to pass.
Exit 1 signals a failure, missing case or bracket discrepancy. Exit 2 signals
invalid or unsupported input. Exit 3 means consistent arithmetic without
verified checkpoints. A source SHA-256 identifies the input bytes.
The statistical checks support up to 100,000 combined hits per case
and up to 100,000 expected hits per binomial tail calculation.

### Authenticate the stopped campaign

Set `EVIDENCE` to the original sealed 96d61b5 snapshot root containing
`SHA256SUMS` and `C10/precision/stopped/`. The private checkpoints and
driver are excluded from the source distribution. With these files available,
use the original summary or its limits-only rescore.

```sh
python3 -B validation/cohort_audit.py "$SUMMARY" --archive "$EVIDENCE" > verified.json
```

The [verifier](cohort_identity.py) authenticates the original inventory
and executable separately. It binds every task to an input hash, row, seed,
ordinal and half-open counter interval. The global offset is the batch ordinal
times 20,000,000, with a shortened final batch. Identical retries count once.
Changed retries, unknown tasks, changed study windows, substituted references
and self-consistent replacement checksums fail. Incomplete rows retain the
exact missing ranges and cannot contribute to the completed population.

The archive contains 5,281 of 6,224 batches. The 51 complete rows
account for 102,743 hits in 87,206,388,527 trials. Missing batches
(14 for row 41 and 929 for row 42) preclude scoring either row.
For a replication, specify independent draws, stopping rules and
simultaneous confidence limits before sampling.

### Independent endpoint control

An optional validation-only program uses Boost.Math inverse beta quantiles
at 50 decimal digits. With Boost headers installed, run it on the verified
report. The library and ordinary tests have no Boost dependency.

```sh
c++ -std=c++23 -O1 -ffp-contract=off -fno-fast-math -I"$BOOST_INCLUDE" \
  validation/beta_quantiles.cpp -o "$OUT/beta"
python3 -B - verified.json > "$OUT/limits.dat" <<'PYTHON'
import json, sys
for row in json.load(open(sys.argv[1]))["rows"]:
    print(row["row"], *row["native"], *row["central"])
PYTHON
"$OUT/beta" < "$OUT/limits.dat"
```

For each of the 102 recalculated limits, the reported endpoint and its
inward binary64 neighbor bracketed the inverse beta quantile. The largest
relative distance to the quantile was 2.054e-16. This check uses central
limits under the original binary64 confidence convention. One-sided limits
use a different tail allocation.

## What the checks mean

1. **Containment.** Treat the archived hit fraction as the true probability
   and sum both inclusive binomial tails at the native hit count. Each must
   reach half the excluded probability of a central 99.99% interval. The
   calculation uses 85 decimal digits and sums each tail directly. It also
   checks the archived point against the recorded native interval.
2. **Interval brackets.** For each interior count, the tail at the reported
   lower or upper endpoint must be at most its target. Moving one binary64
   step toward the observation must make that tail larger than the target.
3. **Other original checks.** Compare the reported intervals for overlap.
   Require a positive native fraction with both endpoint distances at most
   10% of that fraction. Recompute the [original two-sample check](README.md#orbital-and-region-studies)
   with rational adjusted variances and the original strict cutoff of 0.001.
   The code checks the recorded decisions, without requiring bitwise
   identity of two independently calculated Gaussian p-values.

The conditional diagnostic assumes independent binomial draws with a
common probability and fixed sample sizes. Given `k` hits across `n` and `m`
trials, the weight of a split with `i` native hits is
`choose(n, i) × choose(m, k − i)`. The two-sided Fisher probability sums
all weights at most the observed weight, including ties, and divides by
the total. Weight comparisons and summation use integers. A separate
Bonferroni diagnostic multiplies this value by all 53 planned comparisons
and caps it at one.

The archive informed the native sample sizes. Its exact sampling window
and stopping history are unknown. The campaign also stopped before all
planned comparisons finished. Those conditions limit interpretation of
fixed-margin tests. The diagnostics do not change any original criterion,
establish equivalence, or distinguish simulation bias from sampling variation.

## Recorded results

Recomputing the limits corrected 17 bracket failures across 16 cases.
All 102 recalculated endpoints passed the bracket checks. The decisions
on the 51 complete cases stayed the same. Both audits exited with status 1.

| Input in the private stopped study | SHA-256 |
| --- | --- |
| `results/summary.json` | `303c283be6de144cca11c3b5b05772557a22ac5a5d89877e5feab593042fa749` |
| `preflight/final-limits.json` | `ac5ab4f692ca61606fc5858709b142841247b0e3f8624eb298fd453c3df9bec1` |

Row 45 recorded 2,205 hits in 13,355,592,655 trials. The archived fraction
was 599/4,000,000,000 = 1.4975 × 10⁻⁷. It falls below the native central
99.99% interval [1.51771692, 1.79210626] × 10⁻⁷. Treating the archived
fraction as fixed gives an upper tail of 3.37152905 × 10⁻⁶, below the
required 5 × 10⁻⁵. The adjusted two-sample test accounts for variation in
both fractions and passes its separate 0.001 cutoff (p = 0.03164915).
The conditional diagnostic gives 0.03503485. Its smallest value across
the completed cases is 0.01035941 on row 28, or 0.54904860 after
multiplying by 53.

## Small replication pilot

The [pilot](replication.py) reproduced the same hit counts in serial,
reverse and restarted runs. **None of the four rows met the precision
target.** The three schedules reuse 32,772 distinct trials.

Each of the four CDMs has 8,193 trials split
into 4,096, 4,096 and 1. The pilot uses the native two-body model with
independent Gaussian errors in equinoctial elements and the original
hard-body radius. Each trial counts any overlap in the analytical sampling
window, including initial occupancy. Each shard receives a distinct Philox
key and its own zero-based local counter. No key occurs in the stopped
campaign. Any missing draw or changed checkpoint fails the run.

Record the printed plan SHA-256 independently before starting the run.
Set `PIN` to that digest, and use an unused directory for `PILOT`.
The plan binds the binary, original roster, comparison rules, row hashes,
keys, index ranges and budget. The runner refuses changed plans, including
plans with a larger budget. Retain the report SHA-256 separately as
`REPORT_PIN` before requesting the offline recount.

```sh
worker="$BUILD/conjkit_orbital"
python3 -B validation/replication.py freeze "$worker" "$PLAN"
python3 -B validation/replication.py run "$worker" "$PLAN" --sha256 "$PIN" \
  --handoff "$HANDOFF" --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --out "$PILOT"
shasum -a 256 "$PILOT/pilot.json"
python3 -B validation/replication.py verify "$worker" "$PLAN" --sha256 "$PIN" \
  --report-sha256 "$REPORT_PIN" --out "$PILOT"
```

Verification rechecks all 36 files, totals the counts from each schedule
and checks the separate endpoints. It reads the executable to verify its
hash without starting workers. Exit 0 confirms the replay and arithmetic
only. The first verification used the exact binary64 driver confidence
`0.9999` and detected an inward rounding of two ULPs at zero hits in 8,193
draws. The affected central upper limit was `0x1.3cae75be77957p-10`.
The corrected executable brackets the zero-hit and all-hit tails by compensated
integer powers. Its central upper limit is `0x1.3cae75be77959p-10`.
A repeat with a separately frozen executable preserved every count.

| Row | Hits | Trials | Simultaneous lower | Simultaneous upper | 95% one-sided zero-hit upper |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 170 | 8,193 | 0.01475508 | 0.02818461 | Inapplicable |
| 41 | 0 | 8,193 | 0 | 0.00137703 | 0.00036558 |
| 42 | 0 | 8,193 | 0 | 0.00137703 | 0.00036558 |
| 45 | 0 | 8,193 | 0 | 0.00137703 | 0.00036558 |

The family error budget of 0.0001 gives each of eight Clopper–Pearson
tails 0.0000125 by Bonferroni allocation. Within each row the model assumes
independent Bernoulli trials. The precision test requires a positive
estimate with both simultaneous interval endpoints within 10% of that
estimate. A zero count gives the separate one-sided 95%
upper limit `1 - 0.05^(1/n)`. A strict upper limit below 1e-7 requires
at least 29,957,322 independent trials with no hits. The pilot establishes
neither clearance nor a new score for the original study. Completing the
original sample would require the 943 missing batches. A high-precision
replication would need its own trial budget and preregistered design.

| Private evidence | SHA-256 |
| --- | --- |
| First plan | `0bd03d4b34c3c74541dc6584f8f565d565b9a4e2ed3bf35daafff0464a43888e` |
| First report, failed marginal audit | `d9c3095a8df4ac1a430e3a625ca2c9f10e451c49a0330721c2c2a740d686d2cb` |
| Corrected replay plan | `781e95fa2181a726768a249e0a2cde0787d33c535cc848e991320c3128852e40` |
| Corrected replay report | `374cadc58e6c8626fe040a4e6d294fded5b75b4e0debc2cb90adde62956dff3d` |
