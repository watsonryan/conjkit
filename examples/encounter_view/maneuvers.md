<!--
@file maneuvers.md
@brief Compare transverse impulses against coast for a declared local catalog and time window.
@author Watson
-->

# Compare maneuvers and screen the supplied objects

A −0.075 m/s transverse impulse one hour before closest approach
brings TEST-2 below the 10⁻⁴ review level. It also brings TEST-11
within 5.16 m of the primary, raising its estimated collision probability
(Pc) to 0.379.

The [synthetic plan](demo/plan.json) screens TEST-1 against TEST-2,
TEST-11 and TEST-12 within ±60 s of the reported time of closest approach
(TCA), 00:00 UTC on February 29, 2024. The table compares two pairs
against coast (no impulse).

| Trial | TEST-2 miss (m) | TEST-2 Pc | TEST-11 miss (m) | TEST-11 Pc |
| --- | --- | --- | --- | --- |
| Coast | 100 | 0.00442 | 235 | 1.36 × 10⁻¹² |
| −0.075 m/s, 1 h lead | 332.29 | 9.84 × 10⁻²⁵ | 5.16 | 0.379 |
| −0.075 m/s, 4 h lead | 375.91 | 1.23 × 10⁻³¹ | 41.56 | 0.181721 |

The calculator assumes independent errors and freezes each object's
local position covariance. It propagates a new trajectory for each
impulse. To compare paths that already include the maneuver, use the
[supplied trajectory study](../../docs/study.md).

After [building both examples](README.md), run the following commands
from the repository root. Choose a new output directory for each run.

```sh
export CONJKIT_VIEW="$PWD/build/view/encounter_view"
export CONJKIT_MANEUVER="$PWD/build/view/maneuver"
python3 -B examples/encounter_view/review.py \
  --history examples/encounter_view/demo/history.json \
  --driver "$CONJKIT_VIEW" --plan examples/encounter_view/demo/plan.json \
  --maneuver "$CONJKIT_MANEUVER" --out build/first-review
```

Open `review.html` and select **Maneuver screening**. Compare **Target Pc**
with **Highest Pc across objects**. Select a cell to inspect the timing,
coast and trial results for each object. A **+** identifies a pair whose
collision probability (Pc) rose from below the review level to at or
above it. An asterisk marks an option outside the supplied time budget.
The PDF includes the grid and one catalog example per grid page.
If the grid is too dense to label distinct coordinates in print, numbered
rows or columns beginning with # indicate the one-based positions in
`dv_mps` or `leads_s`. The interactive grid keeps the supplied units
for fractional-hour leads and shows whole-hour leads in hours.
`review.json` retains the trial results, model, catalog, plan digest and
source CDM digest. Protect the outputs as you would the source data.

## What the example demonstrates

The six lead times and ten signed impulses give 60 trials. At noon UTC
on February 28, 24 put TEST-2 below the example review level of 10⁻⁴.
Of those, 14 raise another pair from below the level to or above it.
Ten trials leave all three pairs below the level. Eight of those ten
fit the schedule.

The calculator subtracts the six time allowances from each trial's
burn time. For the four-hour trial the burn is at 20:00 UTC and review
is due at 16:30 UTC. A trial falls outside the budget when the review
deadline or burn time arrives, or when the burn exceeds the latest
permitted time. The grid retains those trials.

Revision 6 expires at 17:15 UTC. Of the eight trials that fit the noon
schedule with all pairs below the level, four need a new CDM by review
and all eight need one by burn. At expiration, four still have time
for review, but the source is stale.

The maximum pair Pc alone cannot determine the probability of any
collision across the catalog. This single-pass screen covers only the
listed objects and cannot authorize a maneuver.

## Prepare a plan

Start with a copy of `plan.json` and the [history manifest](histories.md).
Use the mission inputs available at the chosen cutoff. Preserve exact CDM
bytes. The maneuver study requires independent errors (`shared` false)
and a maneuverable primary.

| Field | Meaning |
| --- | --- |
| `synthetic`, `event_id` | Scenario label and exact event identifier in the history. |
| `cdm`, `sha256`, `message_id` | Relative path under the plan directory, lowercase SHA-256 digest of the current CDM bytes and its message ID. |
| `primary`, `target` | Distinct object names in CDM order. The primary must have `MANEUVERABLE = YES`. |
| `epoch_utc`, `tai_minus_utc` | CDM time of closest approach (TCA) with final Z and the fixed integer UTC offset used for the history. |
| `frame`, `model` | Use `GCRF` and `independent-frozen-RTN`. |
| `radius_m`, `cut` | Combined hard-body radius for the CDM pair and inclusive review probability, matching the history. |
| `window_s` | Two signed offsets in seconds from the reported TCA, enclosing zero in their interior. |
| `coast_coverage_s` | Declared validity of the two CDM orbits, spanning the earliest burn through the end of the window. |
| `leads_s` | Increasing positive seconds before TCA. Each burn must precede the entire window. |
| `dv_mps` | Increasing signed, nonzero transverse impulses in m/s. The program adds a separate zero-impulse coast. |
| `required` | Ordered list of unique secondary names, starting with the CDM target. |
| `catalog` | Additional secondaries in the remaining required order. |
| `@file`, `@brief`, `@author` | Optional descriptive metadata. |

Each catalog record supplies an `object` name, `coverage_s` spanning
the complete search window, a GCRF `state` at the CDM epoch ordered
X, Y, Z in meters then the three velocities in m/s, a symmetric positive
definite 3 × 3 position matrix `cov_rtn_m2` and the pair's combined
`radius_m`. The caller establishes catalog completeness and trajectory
validity. The loader checks the declared obligations, rejects unknown
fields, and limits the grid to 100,000 trial and secondary combinations.

## Numerical scope and regression checks

The [native calculator](maneuver.cpp) uses elliptic two-body propagation
with Earth gravity parameter 3.986004418 × 10¹⁴ m³/s². It propagates the
primary back to each burn, changes velocity along the local transverse
axis, then propagates forward. Positive impulses follow the transverse
component of orbital motion. Each orbit must have perigee above
6,378,137 m. A relative acceleration bound of 20 m/s² tests whether
squared separation is strictly convex throughout the window. The solver
requires opposite signs of range rate at the endpoints and bisects for
the unique interior minimum. Each shifted TCA is in seconds from the
original CDM epoch.

The screen rotates each unscaled position block from its own radial,
transverse and normal axes at the new minimum. It freezes the local
matrix entries, assumes independent Gaussian errors and integrates the
[encounter-plane disk](../../docs/geometry.md#encounter-projection).
This fixed 2D comparison may differ from a history value chosen by the
automatic selector. The method excludes velocity uncertainty, maneuver
execution dispersion, drag, perturbations and covariance evolution.
An unbracketed pass, failed convexity check, speed below 1 km/s,
unresolved impulse, invalid covariance or unresolved probability rejects
the entire grid.

```sh
python3 -B -m unittest discover -s examples/encounter_view -p test_maneuver.py -v
```

With `CONJKIT_MANEUVER` set, the tests independently recompute all 183
synthetic pair results using classical orbital elements, a separate
closest-approach iteration and polar disk quadrature. A fourth-order
Runge–Kutta propagation and Gaussian chord integral also check the
first trial for TEST-2 and TEST-11. These comparisons test the stated
model. Assessing tracking accuracy requires independent observations.
