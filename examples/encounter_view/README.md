<!--
@file README.md
@brief Generate an offline relative-motion viewer and SciencePlots sheets from KVN CDMs.
@author Watson
-->

# Conjunction review

Use the [3D viewer](#try-the-public-example) to inspect one encounter,
the [fleet review](#review-a-fleet-and-compare-candidate-burns) to
compare revisions and trial burns, or the [study viewer](#plot-a-saved-v1-study)
to compare trajectories that already include maneuver effects.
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
export CONJKIT_MANEUVER="$PWD/build/view/maneuver"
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
| `--rate-samples 8193` | Request a separate integration if the selector skipped it |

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

## Review a fleet and compare candidate burns

At the [noon cutoff](demo/history.json), 24 of 60 synthetic trials put
TEST-2 below the 10⁻⁴ review level. Of those, 14 raise another pair to
or above it. The [plan](demo/plan.json) covers three secondaries for
120 s centered on the reported time of closest approach (TCA).

```sh
python3 -B examples/encounter_view/review.py \
  --driver "$CONJKIT_VIEW" --history examples/encounter_view/demo/history.json \
  --maneuver "$CONJKIT_MANEUVER" --plan examples/encounter_view/demo/plan.json \
  --out build/first-review
```

Open **`build/first-review/review.html`** offline.

1. In **Fleet & revisions**, select **TEST-1A**. Local Pc first exceeds
   10⁻⁴ at revision 4. By noon on February 28, 2024, revision 6 gives
   Pc ≈ 0.00442. Both the miss distance and the covariance changed.
2. Use **View in 3D** or a prior revision's **3D** button for nominal
   motion from that exact CDM before trial impulses.
3. Compare each review deadline with the latest allowed burn. The six
   time allowances total 3.5 h. `review.pdf` orders events by priority
   on a common time axis.
4. In **Maneuver screening**, inspect each trial's target Pc, highest
   individual Pc, new crossings, miss distances, times and remaining slack.

Each PDF page has a 300 dpi PNG. Store the SHA-256 of `review.json`
separately as `REVIEW_SHA256`. The renderer checks the receipts,
diagnostics, selected records, trial roster and schedule before
reprinting without the native executables.

```sh
python3 -B examples/encounter_view/review.py \
  --saved-review build/first-review/review.json --sha256 "$REVIEW_SHA256" \
  --out build/reprint
```

For [fleet-only review](histories.md), omit `--maneuver` and `--plan`.
A [combined report](maneuvers.md) requires a plan matching the highest
visible revision of one event. The launcher checks event and digest
before opening the CDM. A cutoff change can invalidate the plan.

Set `CONJKIT_BROWSER` to trusted Chromium for headless control tests.

## Publish a trial and its message history

The four-hour trial needs a new CDM by burn time. On February 28,
review is due at 16:30 UTC, the source expires at 17:15 UTC and the
burn is at 20:00 UTC. Select the trial by lead time and signed Δv.

```sh
python3 -B examples/encounter_view/review.py \
  --saved-review build/first-review/review.json --sha256 "$REVIEW_SHA256" \
  --lead-s 14400 --dv-mps -0.075 --out build/trial-review
```

`review.html` opens on the selected trial. Switch between **Highest Pc
across objects** and **Target Pc**. Other crossing warnings remain
visible. Selection updates coast and trial markers, range, timing,
schedule and source age. Tiny values share the left edge. Read the
table or export for precision.

| Publication file | Synthetic result |
|---|---|
| `revisions.pdf` | Across six TEST-1A revisions the miss falls from 575 to 100 m and the major-axis standard deviation from 165 to 31 m. |
| `history.pdf` | Trial Pc falls to 1.23 × 10⁻³¹ for TEST-2 and rises to 0.181721 for TEST-11. |
| `history.csv` | 180 pair calculations for the trials and three for coast |

Both PDFs include matching 600 dpi PNGs and text captions. The vector
figures use embedded fonts and [IEEE double-column width](https://journals.ieeeauthorcenter.ieee.org/create-your-ieee-journal-article/create-graphics-for-your-article/resolution-and-size/)
of 7.16 inches. Check venue requirements.

The focused layout supports three secondaries, up to six lead times
and ten signed impulses. Otherwise use the standard `review.pdf`.
The [impulse example](maneuvers.md) propagates each trial for one pass.
Use a [trajectory study](../../docs/study.md) for paths that already include maneuvers.

## How to read an encounter

* **Relative motion.** Scrub time or compare **Jump to TCA** and
  **Jump to peak**. The primary stays at the origin and markers are
  symbolic. Axes use equal scales in the primary radial, transverse and
  normal frame frozen at reported closest approach. If markers overlap
  in the projection, check 3D separation. The viewer interpolates 321
  evenly spaced two-body samples. The ±1 h display limit applies only
  to the plot.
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
