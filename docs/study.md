<!--
@file study.md
@brief Run an installed comparison, trace transferred risk and independently check saved results.
@author Watson
-->

# Compare supplied trajectories

For a direct comparison against a catalog, use
[`conjkit compare-trajectories`](../README.md#compare-trajectories).
Use a study to compare revisions at a fixed receipt cutoff, preserve
the inputs and methods, and verify results against a reference.

The [C++ comparison](../examples/trajectory_comparison/trajectory_comparison.cpp)
and [CLI fixture](../tests/study/fixtures/build_cases.py) use the same
4 ms transfer case. A 10 m shift along the y-axis removes two A–B visits and introduces
one A–C visit. Supply trajectories with maneuvers already applied.
Each replacement has its own states and covariance samples. The history
record identifies the supplied product. It cannot substitute for the
trajectory or change any of its samples.

A visit is a pass through the 5 m screening sphere. The table gives
closest-approach times from the start of the window and expected
inward crossings of the 1 m hard-body sphere over the full window.

| Pair | Confirmed visits inside 5 m | Expected entries into 1 m |
|---|---|---|
| A and B | 1 and 3 ms | 0.7869386822 |
| A and C | None | Less than 1e−12 |
| Alternative A and B | None | Less than 1e−12 |
| Alternative A and C | 2 ms | 0.3934693403 |

The [analytic check](../tests/study/check_run.py) assumes independent
Gaussian position errors with covariance 0.5 I m² per object and zero
velocity error. Relative variance is 1 m² per axis. For a constant
position offset, both B passes share the same transverse error. The
probability of any overlap is about 0.39347, from 1 − exp(−1/2).
A crossing on each pass contributes two entries. Adding the two local
probabilities would double-count almost every overlap.
To estimate the fraction of trials with at least one contact, use
[paired trajectories or joint error factors](advanced_pc.md#contact-over-a-time-window).

## Build the optional application

The host CLI uses system zlib for compressed reference files and fleet scratch
storage. The installed C++ libraries have no parser or zlib dependencies.
Choose a mode for yaml-cpp and RapidJSON before building.

| Mode | Configuration | Source |
| --- | --- | --- |
| SYSTEM (default) | `cmake --preset cli` | Installed yaml-cpp 0.9.0 exactly and local RapidJSON headers. CMake checks header availability only for RapidJSON. |
| FETCH | `cmake --preset cli -DCONJKIT_DEPENDENCIES=FETCH` | [Pinned commits and SHA-256 checksums](../cmake/dependencies/fetch.cmake) for yaml-cpp 0.9.0 and RapidJSON 1.1.0. First configuration needs network access. |

CMake [patches affected RapidJSON headers](../cmake/rapidjson.cmake)
in a private build directory. To prepare an offline SYSTEM installation
from the pinned sources, build and install [the parser project](../cmake/dependencies/CMakeLists.txt)
once on the target platform. Set `CMAKE_PREFIX_PATH` to that prefix.
Use a clean build directory when changing dependency sources.

The CLI writes requested reports and JSON to standard output and
diagnostics to standard error. Library callers receive typed results
and can route errors to their application's logger.

From the project root, use fresh output paths.

```sh
cmake --build --preset cli
ctest --preset cli
cmake --install build/presets/cli

cli="$PWD/build/presets/cli/install/bin/conjkit"
work="$(mktemp -d)"
python3 -B tests/study/fixtures/build_cases.py --out "$work/cases"
"$cli" methods --json
for name in plane transfer; do
  "$cli" validate "$work/cases/$name.yaml" --json
  "$cli" run "$work/cases/$name.yaml" --out "$work/$name"
  python3 -B tests/study/check_run.py --case "$name" --run "$work/$name"
  "$cli" verify "$work/$name" --reference "$work/cases/$name.reference.json" --json
done
"$cli" render "$work/transfer" --out "$work/report"
```

`$work/report/index.html` gives closest-approach brackets in nanoseconds
since 1970-01-01 00:00:00 TAI. In a Release run with Apple Clang 17,
the first A–B bracket spanned 999,938 to 1,000,062 ns after screening
started. Its 124 ns width measures numerical resolution. Orbit
uncertainty requires separate evidence. The [saved-study viewer](../examples/encounter_view/README.md#plot-a-saved-v1-study)
plots elapsed time and writes PDF, 600 dpi PNG and offline HTML.

Keep the SHA-256 of `checksums.json` outside the run in trusted storage.
Replacing a directory also replaces its checksum list.

## Covariance settings

For Foster, Elrod and principal circle, set `options.covariance_policy`
to `cara` (default) or `strict`. A positive `minimum_variance_m2` overrides
the method floor and conflicts with `strict`. Results record the original
and adjusted variances. Assessments group disk estimates by the applied
floor so that changing the Gaussian does not produce a method disagreement.

For an entry integral, `transport: sampled` and `orbital: false` select
kinematic interpolation. Set `transport: cara` and `orbital: true` together
to transport covariances along the supplied mean trajectory. This option
accepts `covariance_policy` and integrates the full requested window with
time screening disabled. Omit both `interpolation` and `degree` from the
synthetic products for this mode. Geometry uses the default cubic Hermite
interpolator. The orbital integral uses the [five-point model](ephemeris_pc.md)
and requires synchronized states and covariances.

## Stream results

Use `--stream` when retaining every completed rate history would consume
too much memory. Run the same case into a new directory.

```sh
"$cli" run "$work/cases/transfer.yaml" --out "$work/streamed" --stream
cmp "$work/transfer/checksums.json" "$work/streamed/checksums.json"
```

Both modes use the same estimator order and produce the same v1 files.
Streaming writes one row at a time, then reads the staged file in key
order to compute the scientific digest. Memory still grows with the
input catalog, visits, row index and any requested policy diagnostics.
A write failure discards the staging directory. Exit 4 publishes a
partial study with explicit missing results.

## Compare the plan with what flew

In `post.yaml`, the synthetic reconstruction of command `9007199254740993`
restores A's original path. The two A–B visits return and the A–C visit
disappears. The six scenario–pair combinations yield six full-window
counts and five local diagnostics. Attribution to a command requires
a linked execution record.

```sh
for name in stress post replay; do
  "$cli" validate "$work/cases/$name.yaml" --json
  "$cli" run "$work/cases/$name.yaml" --out "$work/$name"
done
"$cli" compare "$work/post" "$work/replay" --json
```

| Workflow | Input contract | Meaning |
|---|---|---|
| `method_comparison` | Fixed plane and ordered requests | Compare diagnostics without a truth label |
| `pre_execution` | Nominal products, proposals and any mandatory dispersions | A stress case has a trial ID and no probability weight |
| `post_execution` | Candidate plus at least one independently linked reconstruction | Compare each supplied measured arc against its identified parent |
| `historical_replay` | Recorded products, role evidence and original cutoff | Use only receipts available at the frozen instant |

* `execution_roster` pins the protected ID, cutoff, window, roles,
  ancestry, history digests and effective revisions in `conjkit.executions/v1`.
* The executed `conjkit.maneuver/v1` record and its `conjkit.execution/v1`
  measurement must agree on object, command, epoch and plan digest.
  The proposal must be available by execution and the measurement by
  receipt of the reconstruction. Use a trusted archive to authenticate
  these records.
* Each reconstruction replaces one object's trajectory for a command
  executed by the start of the prediction window. It excludes unflown
  parent changes. Separate measurements do not imply a joint reconstruction.

## Use the other native study sources

YAML exposes `Plane` and `Campaign`. The [C++ study API](../study/include/conjkit/study.hpp)
accepts three additional `StudySpec` alternatives.

| Source | Use |
|---|---|
| `LocalEncounter` | Compare Hall diagnostics, reductions and integrals. For a full selector trace use `Operation::automatic` and one required `conjkit.multistep.run` request. |
| `GeneratedEnsemble` | Run indexed orbital sampling, simple dynamics or numerical simulation. Preparation charges all requests against the trial budget, including repeats. |
| `ImportedEvidence` | Check original BFMC bytes against an independently pinned request. No new trials are generated. |

Check `Row::specialized` for typed results, errors, support, uncertainty
and review flags. A successful run grants no clearance.
See the [method inventory](method_inventory.md) and [typed adapters](methods.md).

## Examine an incomplete run

The last C sample in `partial.yaml` lacks covariance. Both C totals
are `null` with status `missing_covariance`. A zero would indicate a
computed count. Exit 4 preserves geometry, B results and partial histories.

```sh
status=0
"$cli" run "$work/cases/partial.yaml" --out "$work/partial" || status=$?
test "$status" = 4
python3 -B tests/study/check_run.py --case partial --run "$work/partial"
"$cli" compare "$work/transfer" "$work/partial" --json
"$cli" render "$work/partial" --out "$work/incomplete-report"
```

| Exit | Interpretation |
|---|---|
| 0 | Requested work completed. A high estimate can still return 0. |
| 2 | Invalid argument, case, method combination or option |
| 3 | Missing, inconsistent or unauthenticated input, result or reference |
| 4 | Missing mandatory work in a saved run, including incomplete coverage during verification |
| 5 | Complete reference comparison with one or more failures |
| 6 | Internal or publication failure, including a destination already in use |

## Reassess a saved run

```sh
"$cli" assess "$work/transfer" --policy "$work/cases/policies/research_v1.json" \
  --as-of 2025-01-01T00:00:00Z --out "$work/review"
"$cli" compare "$work/transfer" "$work/review" --json
```

Assessment leaves the science rows unchanged. Campaign inputs (catalog,
offsets, maneuver histories and products) must be available at both
cutoff and assessment. Receipt is inclusive and expiry exclusive.
Prediction coverage is a separate check. Regenerate campaigns missing
`resolved.archive_clocks` from trusted inputs. Planes need no clocks.

The v1 file policy reports diagnostics only. To decide either threshold
test, C++ `study::assess` needs a current independent enclosure [L, U]
for the probability of overlap on the exact domain
(`sequence::Code::independent_enclosure`). Local plane estimates, entry
counts and selector results cannot establish these bounds.

| Test at threshold T | Yes | No | Unknown |
| --- | --- | --- | --- |
| Planning, probability ≥ T | L ≥ T | U < T | L < T ≤ U or no valid bounds |
| Post-execution, probability ≤ T | U ≤ T | L > T | L ≤ T < U or no valid bounds |

[Verification](../study/comparison.cpp) matches method, revision, quantity,
object order, scenario and ordinal. The error bound is
`max(absolute, relative × |expected|)`. Equality passes unless the
reference requests a strict comparison. A missing value fails.
The JSON result sets `passed` only if both `values_passed` and
`coverage_complete` are true. Matching counts can coexist with unresolved
geometry or unassociated visits. In that case `verify` returns 4.
Missing or mismatched required values take precedence and return 5.

## Native clients and input contract

```cmake
find_package(conjkit CONFIG REQUIRED COMPONENTS study)
target_link_libraries(my_client PRIVATE conjkit::study)
```

Use `<conjkit/study.hpp>` or choose a [focused study header](architecture.md#choose-a-study-header).

1. Pass [native or OEM products](trajectory.md) to [`study::prepare`](../study/include/conjkit/study/preparation.hpp)
   through `StudySpec`. Use a separate `Workspace` for each concurrent run.
   Each replacement must match the baseline catalog ID and `object_id()`.
   Increase its revision, change the source digest and keep creation and
   receipt times at or after those of the product it replaces.
2. For independent coverage, populate `Campaign::required_executions`
   before preparation. Pin the protected object, cutoff, window, baseline
   revisions and digests. Include each alternative's parent, history digest
   and all effective changes, including inherited replacements. In the
   [roster test](../tests/study.cpp), changing A or B alone removes two encounters. Changing both
   restores them.
3. Preparation rejects omitted duties and stale replacements. Execution
   rechecks ordered pair, method, visit keys and counts.
   Call `RunSummary::reconciles` with the original preparation or a copy
   to check this inventory even on partial runs. A new preparation has a
   different identity. Without a separate roster, completeness covers only
   supplied cases. [Reconciliation](architecture.md#what-reconciliation-guarantees)
   checks scalar consistency without recomputing the estimates.

Use `study::execute` to own the full result. The optional callback
can reject rows, but this mode keeps them all. For [streaming](#stream-results),
pass a `study::ResultWriter` to `study::execute_streaming`. Stage each
row privately. The executor calls `commit` once after checking the
inventory and calls `rollback` on rejection or exception. Writer
exceptions propagate after rollback. Check `complete()` even after a
successful commit. The [directory writer](../apps/case_io/write.cpp)
implements this contract for the CLI.

Use [typed assessments](evidence.md#typed-probability-records) when
comparing results. For example, the two A–B probabilities in the transfer
case belong to different visits. They cannot form one comparison group.

The [v1 schema](../schemas/study-v1.schema.json) accepts fixed SI planes
and synthetic supplied campaigns. It has no general CDM importer or
maneuver scheduler. Paths resolve relative to the case file. Pin raw
SHA-256 digests, receipts, revisions, offset coverage, conditioning,
roles and uncertainty ownership. Unknown fields, duplicate keys, YAML
merges, aliases and implicit type changes fail. Optional reference-only
methods remain visible as unavailable.

Use meters, m/s, nanoseconds for spacing and seconds for screen refinement
and maximum integration step. The fixture uses TAI − UTC = 37 s. Keep screening and
hard-body radii distinct. The rate model requires independent errors.
Request a full-window count even for pairs with no geometric visits.

Supply at least two samples in strictly increasing UTC order, including
both ends of `support_utc`. Each can supply a symmetric `covariance_si`
matrix with either three position coordinates or six state coordinates
in Cartesian position then velocity order. Both support local Pc.
The study's sampled entry model needs 6×6 at both ends of each bracket.
A 3×3 input leaves the count null with status `missing_velocity_covariance`.
The affected segments record `covariance_mismatch` as two flags in primary,
secondary order. Missing covariance gives `missing_covariance`. The reader
keeps gaps explicit even when a later sample includes a matrix.

## Inspect a published directory

| File | What to inspect |
|---|---|
| `manifest.json` | Raw source digests, resolved options, products, method versions, clock, compiler and scientific digest |
| `inventory.json` | Required attempts, counts and unique storage keys |
| `results.jsonl` | One native attempt per line, including absent results, visit index and calculation support |
| `coverage.json` | Pair duties, visit brackets, introductions, removals and incomplete work |
| `assessment.json` | Policy, epoch and both threshold directions, or no requested assessment |
| `checksums.json` | Five payload digests, written last before publication |

Parse decimal strings for TAI nanoseconds and large counts as integers.
Compare by identity. Request order sets ordinals, and a renamed scenario
appears as missing or extra. Incompatible configurations or visit scopes
suppress numerical deltas.

New v1 runs use `resolved.key_revision = conjkit-row-v2`. Keys bind
stage and exact visit support. The scientific configuration binds input
roles, digests and clocks independently of the paths kept in the manifest.
Legacy runs retain their original key formula. Preserve them for revision
comparisons.
