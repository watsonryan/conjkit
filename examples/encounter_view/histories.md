<!--
@file histories.md
@brief Prepare a receipt archive, reproduce a fleet review and interpret its deadlines.
@author Watson
-->

# Review a CDM history

The [synthetic archive](demo/history.json) contains 16 messages for five
events. TEST-1A first exceeds the 10⁻⁴ review level at revision 4.
The table shows how the local collision probability (Pc) changes with
the receipt cutoff on February 28, 2024. Both the miss distance and
the principal standard deviations change between revisions.

| Cutoff (UTC) | Visible messages | TEST-1A revision | Miss (m) | Major / minor σ (m) | Local Pc |
| --- | --- | --- | --- | --- | --- |
| 09:00 | 12 | 5 | 135 | 49 / 36 | 5.31 × 10⁻⁴ |
| 12:00 (default) | 16 | 6 | 100 | 31 / 30 | 4.42 × 10⁻³ |

The archive sets a 20:00 UTC review deadline for TEST-1A. Revision 6
expires at 17:15 UTC, so the noon report flags a refresh before review.
At noon only TEST-1A and TEST-3A exceed the Pc cut. All five events
receive **Escalate** because their latest CDMs have all-zero
position–velocity blocks. The [velocity check](../../docs/multistep.md)
flags each plane estimate for review. The queue lists TEST-5A first
because its deadline is earliest.

After [building the viewer and setting `CONJKIT_VIEW`](README.md#try-the-public-example),
run these commands from the repository root. Use a fresh output directory
for each cutoff.

```sh
python3 -B examples/encounter_view/review.py \
  --history examples/encounter_view/demo/history.json \
  --driver "$CONJKIT_VIEW" --out build/first-fleet
python3 -B examples/encounter_view/review.py \
  --history examples/encounter_view/demo/history.json \
  --driver "$CONJKIT_VIEW" --as-of 2024-02-28T09:00:00Z --out build/earlier-fleet
```

Compare `review.html` or `review.pdf` in the two output directories.
Both use synthetic observations and review deadlines.

## Prepare an archive

Start with a copy of the JSON manifest and original [KVN CDM files](../../io/README.md).
Supply the policy, event associations and review deadlines that were known
at the chosen cutoff. Preserve the original bytes and delivery records
privately. A cutoff cannot reconstruct a policy or message overwritten later.

| Field | Meaning |
| --- | --- |
| `synthetic` | Boolean identifying an invented scenario. |
| `as_of` | Inclusive receipt cutoff. The command-line override takes precedence. |
| `tai_minus_utc` | Integer offset of 10–99 s, supplied by the caller and constant across the study. |
| `shared` | Use both density responses when true. False selects independent errors. |
| `cut` | Inclusive local Pc comparison in (0, 1]. |
| `max_age_s` | Positive whole seconds from CDM creation until the message is stale. |
| `max_tca_drift_s` | Largest allowed difference between any two visible reported times of closest approach (TCA) for an event, in whole seconds. |
| `events` | Nonempty list of explicitly associated encounters. |

Use UTC timestamps such as `2024-02-29T00:00:00.123456789Z`. Calendar and
ordinal dates in 1972–2261 are supported. Manifest times require a final
`Z`. Arithmetic uses integer nanoseconds and 86,400 seconds per day. A
study across a leap second requires [table-based time conversion](../../io/README.md#time-coverage)
outside this example.

Each event has a unique printable `id`, a mission-supplied `review_by`
before its current TCA and a nonempty `revisions` list. An optional
positive `radius_m` overrides the combined hard-body radius for that
event. Otherwise every message must supply the radius.

Each revision needs a positive integer `revision`, the actual `received`
time and a `file` path relative to and contained within the manifest
directory. Optional `sha256` pins the exact bytes with a lowercase hex
digest. The report records a digest even without a pin. Events may repeat
an object pair at different encounters. A single event must retain the same
originator and ordered catalog and designator pairs. The latest names
serve as labels. Equal names get catalog and designator suffixes.

The loader skips future files before opening them. It rejects unknown
receipt times, creation after receipt, conflicting associations, repeated
visible CDM bytes and duplicate revision numbers within an event. A late
delivery appears in receipt order and carries a `late` flag. The highest
visible revision remains current. Equal receipt times sort by revision.
Keep cancellations, retransmissions and unresolved conflicts in the full
[history archive](../../docs/history.md) and supply this example with a
resolved CDM sequence.

## Read the queue

The native selector recalculates each visible message using the
[encounter assumptions](README.md). The principal standard deviations
come from each revision's combined encounter-plane covariance. The joint
95% Gaussian area is `2π ln(20) σ_major σ_minor` in square meters.
The plane may rotate between updates. Changes in axis lengths describe
modeled uncertainty and cannot establish tracking accuracy. The
`review.json` record retains provider decimal tokens separately from
local binary64 estimates and records the selected method. If local geometry fails, the report keeps the receipt, provider
method and source bytes. It marks the local result unavailable, leaves
gaps for missing values and flags the study as incomplete.
A digest mismatch or an invalid roster still blocks publication.

At the age limit the latest observation becomes stale, even when time
remains before review. Each event records age in integer nanoseconds as
a decimal string and expiration in UTC. The queue flags a refresh if the
message is still current but expires at or before the review deadline.

The queue orders events by the following rules.

1. **Overdue** appears at or after the review deadline while TCA remains ahead.
2. **Escalate** appears when the latest local Pc reaches the cut, the
   model flags review, the estimate is unavailable or the age limit is reached.
3. **Review** retains the remaining upcoming events for human review.
4. **Past** keeps the full history at and after the latest reported TCA.
   Historical events follow every upcoming encounter regardless of Pc.

Within each group, the earliest deadline comes first. At equal deadlines,
missing Pc comes first, then decreasing Pc, then event ID. A low point
estimate cannot establish clearance. The mission supplies coverage, feasible windows
and consequence criteria separately.

## Reproduce the checks

```sh
python3 -B -m unittest discover -s examples/encounter_view -p test_history.py -v
```

Set `CONJKIT_VIEW` to the built executable to include all 16 native
comparisons. The independent control integrates a normal density across
radial slices of the collision disk with 96-point Gauss–Legendre quadrature
and the analytic normal-direction integral. It uses the synthetic CDMs'
diagonal covariances and opposite tangential velocities. The remaining
tests cover time boundaries, late updates, digest and association checks,
rotated covariance, ranking and invalid input.
