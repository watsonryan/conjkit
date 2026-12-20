<!--
@file README.md
@brief Generate an offline relative-motion viewer and SciencePlots sheets from KVN CDMs.
@author Watson
-->

# Conjunction review

Use the [3D viewer](#try-the-public-example) for one encounter and the
[fleet review](#review-a-fleet) for CDM revisions. The viewer reconstructs
relative motion from the two states in each message. To compare two paths,
[supply the nominal and proposed trajectories](../../README.md#compare-trajectories)
or [plot a saved study](#plot-a-saved-v1-study). Both trajectories must
already include any maneuver effects.
Reports contain source data. Protect them like the original messages and trajectories.

## Try the public example

The [synthetic Conjunction Data Message (CDM)](../synthetic.cdm) reports
collision probability (Pc) of 10⁻⁴. At a miss distance of 137 m, the
[C++23 driver](../encounter_view.cpp) estimates disk Pc ≈ 7.34 × 10⁻⁵
with independent errors and a 30 m combined hard-body radius.

[Build and install Conjkit](../../README.md#use-the-installed-package), then run
these commands from the repository root. Use a fresh report directory.
Only the viewer needs the plotting packages. The tested environment used Python
3.9, Matplotlib 3.9.4, NumPy 1.26.4 and SciencePlots 2.2.1.

```sh
cmake -S examples/encounter_view -B build/view -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build build/view --parallel 2
python3 -m venv build/view-env
. build/view-env/bin/activate
python3 -m pip install --only-binary=:all: --no-deps -r requirements/visualization.lock
python3 -m pip check
export CONJKIT_VIEW="$PWD/build/view/encounter_view"
python3 -B -m unittest discover -s examples/encounter_view -v
python3 -B examples/encounter_view/view.py --driver "$CONJKIT_VIEW" \
  --independent --tai-minus-utc 37 --radius-m 30 --cut 1e-4 \
  --out build/first-view examples/synthetic.cdm
```

Open `build/first-view/orbit.html` and `build/first-view/encounters.pdf`.
[`view.py`](view.py) also writes JSON and one 300 dpi PNG per CDM.

Supply key-value notation (KVN) files in display order. Each needs
inertial states and complete radial, transverse and normal (RTN)
covariances. The reader preserves the CDMs and leaves covariances unscaled.

| Option | Effect |
|---|---|
| `--tai-minus-utc` | Use the offset at **reported closest approach** for the batch |
| `--radius-m` | Override every message's combined radius |
| `--shared` | Require both density responses, assume unit correlation of their common driver and compare independent errors |
| `--cut` | Add a review line |
| `--rate-samples 8193` | Request a diagnostic integration if the selector skipped it and the covariance checks pass |

The example CDM has zero position–velocity covariance for both objects.
The [default velocity check](../../docs/multistep.md) keeps the plane Pc,
flags it for review and skips the orbital calculations. Increasing
`--rate-samples` cannot produce a rate history for this input.

The viewer uses the selector's rate history by default. The native export
includes the fixed RTN track, range, both joint contour maps, source text,
method attempts, reasons and review flags. Diagnostic records identify
the parent, source, sample limit, attempted and returned samples, angular
work, refinement, range flags, status and digest. Search and integration
limits share one TAI origin. Only a completed history establishes the
evaluated interval. A failed diagnostic leaves the selected result and
its hash intact.

## Plot a saved v1 study

Set `RUN` to a [published directory](../../docs/study.md#inspect-a-published-directory).
At publication, save the trusted SHA-256 of `checksums.json` externally
as `STUDY_SHA256`. The [renderer](saved_study.py) needs no solver, catalog or original orbits.

```sh
python3 -B examples/encounter_view/saved_study.py "$RUN" \
  --sha256 "$STUDY_SHA256" --out build/study-figures
```

Read full IDs, values, uncertainties, roles and policy in `study.html`.
Each page of the vector `study.pdf` has a 600 dpi PNG such as
`figure-01.png`. See `captions.txt` for captions.

* **Campaigns.** Supplied paths already contain maneuver effects.
  Compare nominal visit bars, closest-approach ticks, hatched gaps and
  unresolved transition markers. Visits start at one. Axes use integer
  TAI nanosecond origins and the saved offset table, retaining TAI in
  gaps. Interval charts require aligned intervals. Small counts may be
  invisible. Partial geometry survives missing totals. Never sum local
  visit probabilities.
* **Fixed planes.** Disk and contours share a metric scale. The table
  preserves binary64 values and reports representable steps from a
  comparable disk estimate. Agreement gives no accuracy guarantee.

The reader checks payloads, duties, requests, source keys, scientific
digest and availability of all inputs at cutoff and reassessment.
Regenerate campaigns missing archive clocks from authenticated inputs.
Rendering preserves native dispositions without recomputing likelihoods.
Digests cannot authenticate an unknown producer.

For offline tests set `CONJKIT_SAVED_STUDIES` to the directory containing
`plane`, `transfer`, `post` and `partial` before running the tests above.
The [generator](../../tests/study/fixtures/build_cases.py) also writes
stress and replay cases. The partial run deliberately exits 4.

## Review a fleet

The [synthetic archive](demo/history.json) contains 16 messages for five
encounters. At the noon cutoff on February 28, 2024, TEST-1A has six
visible revisions. Local Pc first exceeds 10⁻⁴ at revision 4 and reaches
about 0.00442 at revision 6. The miss distance and covariance both changed.

```sh
python3 -B examples/encounter_view/review.py \
  --driver "$CONJKIT_VIEW" --history examples/encounter_view/demo/history.json \
  --event TEST-1A --out build/first-review
```

Open `review.html` to select a receipt and inspect the relative motion
derived from that CDM. The queue compares the message age and the
[review deadline](histories.md) supplied for each event. The report also
includes `review.pdf` and one 300 dpi PNG per page.

`--event` adds a revision figure in PDF and 600 dpi PNG, its caption and
`revisions.csv` for the selected event. Omit it for the fleet report alone.
Keep the SHA-256 of `review.json` separately as `REVIEW_SHA256` to reprint
the report without running the calculator.

```sh
python3 -B examples/encounter_view/review.py \
  --saved-review build/first-review/review.json --sha256 "$REVIEW_SHA256" \
  --event TEST-1A --out build/reprint
```

Set `CONJKIT_BROWSER` to a Chromium executable to test the offline controls.

## How to read an encounter

* **Relative motion.** Scrub time or compare **Jump to TCA** and
  **Jump to peak**. The primary stays at the origin and markers are
  symbolic. Axes use equal scales in the primary radial, transverse and
  normal frame frozen at reported closest approach. If markers overlap
  in the projection, check 3D separation. The viewer interpolates 321
  evenly spaced two-body samples for display. The ±1 h limit applies
  only to the plot. [Trajectory screening](../../docs/pair_screen.md)
  uses the supplied ephemerides.
* **[Encounter plane](../../docs/geometry.md#encounter-projection).**
  The orange disk shows the combined radius. The diamond marks the
  rectilinear mean at closest approach. The vertical axis follows the
  projected primary radial unit vector. If its projected length falls
  below 0.15, the viewer uses the orbit normal. Both axes share one
  scale. Solid and dashed contours enclose 50% and 95% of the Gaussian
  mass. The plot may clip them. The reported standard deviations refer
  to the principal axes.
* **Collision probability (Pc).** Check dependence assumptions. Provider
  comparisons preserve decimal tokens. Local estimates and cuts use
  binary64. Labels round for display. Zero and missing values have no
  log marker. A low estimate cannot establish clearance.
* **Timing.** Compare nominal center range with the dotted sampled peak
  of the inward crossing rate. Read each trace against its own axis.
  The plot spans rates above 0.01% of the maximum plus padding.
  Gaps indicate underflow. [Hall counts](../../docs/hall.md)
  use full integration limits. Conversion to Pc assumes single entry.
  Rate peaks imply neither collision nor new TCA. Diagnostic 3D results
  cannot replace the automatic estimate.

## Ground review limits

JSON preserves original labels, digest, values, flags, methods and
histories. Single-CDM pages do not associate revisions or infer deadlines.
Fleet reports use supplied [receipt histories](../../docs/history.md)
and [constraints](../../docs/geometry.md#review-deadlines). No live
tracking, uncertainty calibration, consequence model or maneuver
authority is available. [Screen every candidate](../../docs/ground.md).
See NASA CARA on [prediction](https://www.nasa.gov/cara/step-1-conjunction-event-prediction/),
[risk assessment](https://www.nasa.gov/cara/step-2-close-approach-risk-assessment/)
and [mitigation](https://www.nasa.gov/cara/step-3-close-approach-risk-mitigation/).
