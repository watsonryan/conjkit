<!--
@file performance.md
@brief Measured costs of a sparse linear replay and a deliberately damaged worker result.
@author Watson
-->

# Linear replay measurements

The [installed replay study](replay_study.md) recovered all 2,048 labeled
contacts in each of 101 runs. Each run detected one deliberately omitted
contact and restored the original checksum after retry. Median elapsed
time was 2.397 s on an Apple M4.

Each run screened all 8,386,560 unordered pairs of 4,096 objects over
four seconds. The index excluded 8,384,512 pairs, leaving 2,048 (0.02442%)
for the workers' linear kernel. Each retained pair had one contact.
The final reports had no missing or extra contacts, gaps, unresolved
rows or faults.

## Screening and verification

The [phase benchmark](../benchmarks/screening.cpp) compares the libraries at
`1e9fec4` with the version that classifies validated tracks directly. Both used
the same driver, Apple Clang 17 on arm64, C++23, Release optimization and
strict floating point. Three alternating pairs of processes each ran one
warm-up and five timed trials per case. Values are median wall times in
milliseconds over the 15 timed trials for each version and case.

| Catalog | Version | Direct index | Freeze | 16 serial jobs | Exhaustive join |
| --- | --- | ---: | ---: | ---: | ---: |
| Sparse | `1e9fec4` | 0.199 | 1.101 | 38.59 | 288.44 |
| Sparse | Direct classification | 0.138 | 0.955 | 16.30 | 209.71 |
| Dense | `1e9fec4` | 16.476 | 0.230 | 156.88 | 681.55 |
| Dense | Direct classification | 9.902 | 0.237 | 163.77 | 469.25 |

Every run recovered 600 hits from 719,400 pairs in the sparse case and
44,850 hits from 44,850 pairs in the dense case. The join still evaluates
every pair. Its median fell by 27% and 31% respectively. Dense job time
rose by 4%. Timings varied between processes, with dense job medians ranging
from 148 to 196 ms before and 147 to 213 ms after. These synthetic measurements
do not establish a throughput guarantee or a reliable difference in dense job time.
The direct scan is a separate traversal. Exclude it when totaling the costs of
partitioned work. See the [build instructions](fleet_index.md#verification-and-benchmark).

## Repeated installed runs

Measurements used a fresh export of `a9afb779eaa6fdaf7d5d53f13de195527a534fdb`
on a ten-core Apple M4 with 32 GiB RAM, macOS 15.7.3 and Apple Clang 17.0.
The Release libraries used C++23, `-O3 -fno-fast-math -ffp-contract=off`.
After one warm-up, 101 separate `replay_study --stress` processes ran
serially with one local worker at a time. The host also ran other builds.
Wall time includes launch, two partitions, reordered replies, omission
detection, retry, revalidation and checking the analytical labels. CPU
time sums user and system time. Percentiles use nearest ranks.

| Per process | p50 | p95 | p99 | Maximum |
| --- | ---: | ---: | ---: | ---: |
| Wall time, ms | 2,397.371 | 2,873.641 | 3,669.261 | 4,279.001 |
| CPU time, ms | 2,033.419 | 2,114.284 | 2,180.426 | 2,326.681 |
| Peak resident memory, MiB | 11.656 | 11.984 | 12.078 | 12.172 |
| Slowest job of 64, ms | 4.741 | 9.422 | 11.008 | 13.024 |
| Slowest job of 112, ms | 4.188 | 10.636 | 14.091 | 44.897 |
| Exhaustive join after retry, ms | 1,038.677 | 1,374.140 | 1,509.071 | 1,831.529 |

Dividing 8,386,560 pair-slabs by the median elapsed time gives
3.498 million pair-slabs per second. This counts each pair once even
though workers and the coordinator can evaluate it several times.

## Where the time went

A separate probe reused the same installed libraries, fixture, label
checks and 64-job partition. It ran 31 times after one warm-up. Each
phase has its own monotonic wall time and process CPU measurement in
milliseconds. The p99 of 31 observations is the maximum. The rows include
alternative checks and overlapping phases, so adding them double counts work.

| Phase | Wall p50 | Wall p95 | Wall p99 | Wall max | CPU p50 |
| --- | ---: | ---: | ---: | ---: | ---: |
| One global index scan | 0.733 | 0.997 | 1.931 | 1.931 | 0.737 |
| Freeze inventory | 2.787 | 3.815 | 6.250 | 6.250 | 2.765 |
| 64 serial worker jobs | 109.765 | 147.236 | 148.251 | 148.251 | 95.411 |
| Integrity alone | 4.471 | 6.784 | 7.617 | 7.617 | 4.181 |
| Exhaustive coordinator | 1,077.623 | 1,377.794 | 1,461.858 | 1,461.858 | 901.647 |
| Detect absent job by integrity | 4.941 | 6.094 | 7.569 | 7.569 | 4.372 |
| Quarantine omitted contact by replay | 1,102.165 | 1,376.051 | 1,405.592 | 1,405.592 | 903.272 |
| Retry one job | 1.289 | 7.094 | 8.588 | 8.588 | 1.290 |
| Retry and reverify all jobs | 1,138.616 | 1,382.833 | 1,525.159 | 1,525.159 | 917.962 |
| Verify restored labels | 1.892 | 6.560 | 8.312 | 8.312 | 1.832 |

An absent packet left an uncovered range. Removing one hit, adjusting
the counters and recomputing the packet digest passed integrity checks
in every probe. Independent labels exposed the omission. Exhaustive
verification rejected the affected 131,072-pair range. Re-executing
that job and rechecking the complete inventory restored the original
digest in every run.

Five additional profiles timed [worker index calls and range verification](../screening/indexing/shards.cpp)
in a disposable source copy. The workers split the triangle into
one-primary runs. Including the retry, they issued 4,191 index calls,
accounting for a median 82.7% of worker time. Each exhaustive
join replayed all 8,386,560 pair-slabs. Range replay accounted for a
median 99.5% of coordinator time. A finer sample timed one
in every 1,024 calls to `fleet::scan`. The empty-call control varied by a
factor of five between profiles, so those timings were too noisy to
attribute a reliable fraction to the individual kernel calls.
A single global index scan took a median 0.733 ms. It skips the
replay that caught the omitted contact, so this timing does not measure
the cost of verifying the worker results.

This experiment covers a sparse linear slab with analytical labels.
Dense orbital workloads, late-product rescreening, maneuver scenarios,
network outages and deployment limits require separate measurements.
No mission deadline was supplied, so deadline misses are unscored.

## Bounded ground replay

On the same shared M4 host, the installed Release [ground replay](../examples/ground_cases.hpp)
took a median **2.354 ms** for three objects. At 24 objects the median
was **23.436 ms** for sparse approaches and **34.494 ms** for a dense
cluster. These are synthetic straight-line crossings spanning 20 ms.
They establish no mission-scale throughput or deadline guarantee.

Each call built and parsed synthetic products from an in-memory template.
It screened one protected object over two 10 ms intervals for the
nominal trajectory, candidate, dispersion and reconstruction, then
assessed the selected CDM and checked the review outcome. One serial
worker handled one pair timeline per job. All cases ran once to warm up,
then in 101 shuffled blocks with a fresh process per case. The installed
ground archive had SHA-256 prefix `e5810dc83dd26613`. An earlier build
produced identical coverage and disposition counts in the same cases.
Only the updated installation contributes to the measurements below.

Wall and CPU times cover the replay call in milliseconds. RSS is the
maximum resident memory per process in MiB. Rate divides the number of
logical pair-slabs by median wall time in seconds. It includes gaps and
counts each pair-slab once, regardless of verification or retries.

| Case | Wall p50 | Wall p95 | Wall p99 | Wall max | CPU p50 | RSS | Rate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Three objects | 2.354 | 2.644 | 3.066 | 3.454 | 2.347 | 2.641 | 6,798 |
| Corrected full replay | 2.436 | 2.717 | 3.733 | 5.412 | 2.424 | 3.266 | 6,569 |
| Adverse maneuver | 2.795 | 3.172 | 3.551 | 4.090 | 2.785 | 2.688 | 5,725 |
| Missing volume | 2.130 | 2.463 | 3.289 | 3.310 | 2.122 | 2.734 | 7,512 |
| Lost reply | 2.480 | 2.863 | 2.954 | 8.790 | 2.472 | 2.719 | 6,452 |
| Loss with retry | 2.778 | 3.622 | 6.158 | 8.585 | 2.774 | 2.766 | 5,760 |
| Emergency notice | 2.352 | 2.751 | 3.115 | 4.565 | 2.353 | 2.906 | 6,802 |
| Sparse, 24 objects | 23.436 | 30.443 | 32.668 | 35.547 | 22.308 | 4.281 | 7,851 |
| Dense, 24 objects | 34.494 | 43.703 | 45.976 | 48.172 | 32.691 | 4.359 | 5,334 |

The three-object baseline retained 2 of 16 pair-slabs and one visit.
A fresh corrected snapshot superseded an alert. The median sum of the
original and corrected calls was 4.813 ms. An adverse maneuver produced
four visits and left three alternatives unassessed. With the first
screening volume withheld, eight pair-slabs remained missing. A separate
missing worker response blocked review until retry. The 101 synthetic
emergency acknowledgments met their supplied deadlines. No mission
deadline or network delay model was supplied.

For the matched catalogs, secondary radial offsets started at 250 m
with spacings of 3,000 m or 4 m. The alternatives moved the primary
19 or 20 m farther away. With a 400 m screening sphere, the sparse
catalog retained 8 of 184 pair-slabs (4.35%) and four visits. The
dense catalog retained all 184 and 92 visits. The dense replay took 47%
longer at the median (34.494 vs. 23.436 ms). Only one CDM was selected.
The 22 additional dense nominal encounters remained unassessed.
Both catalogs blocked review because alternatives still approached a
secondary. Every measured case matched its expected slab classifications.

Separate nominal probes used 101 runs per case. The table gives median
wall times in milliseconds. The direct indexed scan includes refinement.
The coordinator replayed every submitted range. After removing the first
reply, each probe detected the gap, reran the job and restored the original
checksum. The final column sums the new job and the second exhaustive join,
excluding detection and transport.

| Nominal | Indexed scan | Freeze | Jobs | Coordinator | Detect loss | Retry job | Retry and verify |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Three objects | 0.043 | 0.018 | 0.057 | 0.160 | 0.048 | 0.046 | 0.205 |
| Sparse, 24 objects | 0.103 | 0.081 | 0.209 | 0.779 | 0.697 | 0.034 | 0.801 |
| Dense, 24 objects | 0.475 | 0.082 | 0.760 | 1.856 | 1.836 | 0.034 | 2.332 |
