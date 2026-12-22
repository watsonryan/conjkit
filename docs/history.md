<!--
@file history.md
@brief Receipt-cutoff replay, revision history and ambiguous minimum association.
@author Watson
-->

# Provider history

Use `history::replay` to reconstruct what a provider had delivered by a
receipt cutoff and associate each visible record with local minima.
Supply the `history::Receipt` archive, the minima available at that cutoff
and a `history::Query`. The result owns the evidence, replay results and
candidate keys. Link `conjkit::assessment` and include `<conjkit/history.hpp>`.

```cpp
const conjkit::history::Query query{
    .cutoff = cutoff_tai,
    .time_ns = tolerance_ns,
    .miss_m = tolerance_m
};
auto view = conjkit::history::replay(receipts, local_minima, query);
```

All instants use signed TAI nanoseconds since 1970-01-01 TAI. The caller
assigns stable archive keys, converts source times and maintains immutable
evidence as received. Archive each change as a separate record. A CAN
received later than a CDM needs its own receipt timestamp. Updating an old
record in place would expose the later notification to earlier queries.
The caller must also supply a local snapshot available at the cutoff.
The library cannot recover historical inputs from subsequently edited data.

## Visibility and replay

Replay includes receipts dated at or before the cutoff. It drops later
receipts before grouping, association or reporting, so they leave no count,
flag or placeholder. Unknown receipt times contribute only
archive keys to the sorted `unknown_receipt` list, with multiplicity preserved.
This diagnostic list describes undated archive material and cannot establish
what was known at the cutoff. No undated record contributes to a visible row.

The provider's creation time, screening time and TCA have distinct meanings.
A TCA after the cutoff is normal. A creation or screening timestamp later
than receipt sets `inconsistent_time`. The receipt remains visible with its
original timestamps. Only the screening epoch drives the reporting lead time.

Each visible record gets a separate `reporting::replay` call using its own
profile. Unsupported profiles, mismatched screening evidence, invalid IDs
and arithmetic faults stay on the affected row. Routine and emergency
comparisons describe the supplied evidence. Observed CDM, CAN and
cancellation flags remain independent of these comparisons. A cancellation
does not erase any earlier receipt or fill missing geometry from another row.

## Revision semantics

A lineage is the nonzero provider namespace and nonzero archive message ID.
Use the same message ID across revisions of one provider message. Independent
products with unrelated revision sequences require distinct lineages.
The archive ID identifies a particular receipt. Keep original bytes in that
archive. This module compares typed evidence only.

| Field | Meaning at the cutoff |
| --- | --- |
| `duplicate` | At least two visible records share lineage, revision and typed content. |
| `conflict` | The same lineage and revision has multiple content variants. |
| `superseded` | A higher numbered revision is visible, including a cancellation. |
| `late` | A higher numbered revision arrived strictly before this receipt. |
| `expired` | The supplied exclusive validity end is at or before the cutoff. |
| `stale()` | Either superseded or explicitly expired. |

Content includes ordered object IDs, creation time, all delivery flags,
requested profile, supplied validity, screening evidence, screening time,
TCA window, miss and Pc with their numeric representations. Receipt time
and archive ID are excluded. Decimal coefficient and exponent both matter.
A retransmission may be both duplicate and conflicting if another variant
exists. All copies remain present. Without an expiration time, `expired`
is false and the product's validity remains unknown. A missing provider
or message key disables lineage grouping and local association.

Rows sort by receipt time, provider, message ID, revision, archive ID and
typed content. Equal receipt times have no implied temporal precedence.
A conflicting highest revision has no selected winner.

## Associating local minima

A local identity consists of ordered primary and secondary IDs, source,
snapshot and encounter index. The index can start at zero. All other key
components must be nonzero and the objects must differ. Duplicate local
keys are structural errors. Distinct minima remain separate even when
their brackets and miss bounds coincide. Reversing object roles never
matches the original ordered pair.

For each local minimum with matching roles, compare the full provider and
local TCA intervals. If enabled, also compare their overall miss enclosures.
For either comparison an absolute difference equal to the tolerance passes.

- **Yes** means every possible pair of values agrees.
- **No** means even the smallest possible difference exceeds the limit.
- **Unknown** covers straddling intervals and missing required evidence.

Time comparisons use unsigned differences over the full signed instant
range. Miss checks require a finite nonnegative binary64 tolerance in
meters. Set `miss_m` to `std::nullopt` to disable them. Only explicit
`MissMeters::enclosure` evidence supplies bounds. Decimal tokens and binary
point estimates leave an enabled miss check unknown. For an independently
established exact binary value, supply a singleton enclosure. The subtraction
tie check assumes strict nearest-even binary64 arithmetic with gradual
underflow. Avoid fast math and reassociation.

A definite mismatch excludes a link. Remaining candidates appear in
local key order with their individual time and miss comparisons.

| Association | Condition |
| --- | --- |
| `invalid_identity` | The provider identity or object pair is invalid. |
| `none` | No candidate remains. |
| `unique` | One candidate remains and passes every enabled comparison. |
| `uncertain` | One candidate remains with at least one unknown comparison. |
| `ambiguous` | Several candidates remain, even if only one passes every comparison. |

A missing TCA can leave every minimum for an ordered pair in the list.
A reporting fault alone leaves the geometric comparison unchanged.

With R visible receipts and L local minima, sorting and lookup cost
O(R log R + L log L + R log L), plus a visit to every same-pair minimum
and sorting of undated keys. The output can contain R times L candidate
links. No deduplication, nearest-neighbor choice or implicit truncation is
applied. This module provides no risk policy, commands or clearance.

## Verification

Run from the repository root.

```sh
c++ -std=c++23 -O2 -ffp-contract=off -Icore/include -Iassessment/include assessment/reporting/history.cpp \
  assessment/reporting/near_earth.cpp tests/history.cpp -o /tmp/conjkit-history-local
/tmp/conjkit-history-local
```

[Synthetic tests](../tests/history.cpp) cover future and undated records, equal
cutoffs, cancellations and CANs, duplicates, conflicts, expiration, out-of-order
delivery, independent provider namespaces, input reversal, role reversal,
unsupported profiles, identical minima, uncertain intervals, a rounded
subtraction tie and the full signed TAI range.

## Effective delivery and response

`Row::effective_receipt` is the first delivery of a revision in the
cutoff view. A duplicate delivery cannot reset the response clock.
`inactive_since` is the earlier of product expiration and receipt of any
higher revision. A cancellation invalidates the older revision from
that receipt onward. The original alert remains in the history.
`active_at` rejects conflicted, canceled and inconsistently dated
records and any action outside the known lifetime. Supply the
independently established lifetime to the [strict audit](evidence.md).
