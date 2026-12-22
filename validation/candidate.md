<!-- @file candidate.md
     @brief Generate native Pc2D estimates from verified external encounter messages.
     @author Watson -->

# Pc2D candidate generation

The [generator](generate.py) writes one adjusted Pc2D estimate for each
of 53 verified CDMs. Exit 0 means the driver computed every estimate.
[Independent integration](README.md#separating-projection-from-integration)
and [workbook agreement](README.md#adjusted-pc2d) have separate checks.

The Python 3.9 or later decoder passes only the worksheet row, combined
radius, states and position covariance blocks to the C++ [encounter projection](../encounter/include/conjkit/encounter.hpp)
and [disk estimator](../probability/include/conjkit/pc.hpp). It ignores archived
probabilities.

## Build and test locally

Run these commands from the repository root. The synthetic tests need no
external fixtures or mathematical software.

```sh
cmake -S . -B build/validation -DCMAKE_BUILD_TYPE=Release -DCONJKIT_VALIDATION=ON
cmake --build build/validation --target conjkit_candidate --parallel
export CONJKIT_CANDIDATE="$PWD/build/validation/conjkit_candidate"
python3 -B -m unittest validation.test_generate -v
```

Alternatively, compile the driver directly.

```sh
c++ -std=c++23 -O3 -I. -Icore/include -Iencounter/include -Iprobability/include \
    -fno-fast-math -ffp-contract=off \
    validation/candidate.cpp encounter/encounter.cpp probability/planar/pc.cpp -o conjkit_candidate
export CONJKIT_CANDIDATE="$PWD/conjkit_candidate"
```

Without `CONJKIT_CANDIDATE`, the tests compile a private temporary driver
using `CXX` or `c++`. The synthetic corpus includes a two-second correction
to closest approach and an isotropic centered disk with known probability
\(1-\exp(-1/2)\). Eight oblique cases check the projection and disk against
independent Decimal calculations. Two more cases exercise the conditioning
cutoff. A seeded sample of 128 additional encounters varies geometry,
relative speed and covariance scales. Each probability and threshold
decision is checked against the independent calculation.
Tests also cover altered input bytes, absent files, invalid
covariance, malformed results and independence from archived probabilities.

## Generate and score external cases

Set `HANDOFF` to the external reference bundle and `CARA` to a separate checkout
of the [pinned CARA revision](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd).
Keep original file bytes, including LF endings and the actual workbook
content in place of any Git LFS pointer. Use fresh output names outside
both external directories.

```sh
fixtures="$CARA/DataFiles/PcTestCaseCDMs"
python3 -B validation/generate.py --handoff "$HANDOFF" --fixtures "$fixtures" \
    --driver "$CONJKIT_CANDIDATE" > candidate.csv 2> generation.json
```

Run a fresh batch to check the projection, integration and final result
against independent calculations.

```sh
python3 -B validation/precision.py --handoff "$HANDOFF" --fixtures "$fixtures" \
    --driver "$CONJKIT_CANDIDATE" --require-math > precision.json
```

Compare `candidate.csv` to the archived workbook column. The recorded
comparison [exited with status 1](release.md#observed-results) because
50 values missed the 10⁻¹² relative tolerance.

```sh
python3 -B validation/compare.py pc2d --handoff "$HANDOFF" --fixtures "$fixtures" \
    candidate.csv > comparison.json
```

## Inputs and results

The generator verifies the handoff manifest, workbook, replay index and
53 CDMs. It takes only the adjusted target label, message ID and worksheet
row from the index. The fixture decoder reads `COMMENT HBR` in meters,
both EME2000 states in km and km/s, and each lower triangle of the RTN
position covariance in square meters. It converts the state to meters and
meters per second in decimal arithmetic before rounding to binary64.
It assumes a common source epoch. Use the [product readers](../io/README.md)
for general input messages.

The C++ driver assumes independent position errors and a rectilinear
encounter. It uses the compensated projection of the original relative
position onto the plane normal to the relative velocity. The forced
study permits finite normal speeds in m/s and finite offsets in seconds,
subject to the kernels' arithmetic checks. The caller must assess whether
this model applies to an actual encounter.

The generator's `--mode native` and the executable's `native` argument
select the default calculation. Unsupported labels and trace flags return
exit 2 before processing any inputs.

| Generator exit | JSON status | Meaning |
| --- | --- | --- |
| 0 | `generated` | All 53 estimates succeeded |
| 2 | `invalid` | Invalid data or digest mismatch |
| 3 | `reference_unavailable` | External inputs could not be read |
| 4 | `driver_failed` | Missing, malformed or failed calculations |

Command-line usage errors exit 2 and print usage text. The generator
writes CSV to standard output and a diagnostic report to standard error.
The CSV includes the message ID, worksheet row, target, status, disk
probability, radius, signed time correction, speed, miss distance, plane
mean and covariance, principal standard deviations, quadrature evaluation
count and last absolute probability change. The plane fields use the
projection axes returned by `encounter::prepare`. Numeric fields preserve
binary64 round trips.

A numerical failure records an `encounter.*` or `pc.*` status, available
geometry and an empty `disk` field. Other rows stay in the CSV. Invalid
input or incomplete worker output produces no CSV.
