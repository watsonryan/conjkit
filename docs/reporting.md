<!--
@file reporting.md
@brief Reporting inputs and results.
@author Watson
-->

# Reporting inputs and results

[`reporting::replay`](../assessment/include/conjkit/reporting/near_earth.hpp)
checks routine and emergency criteria independently. Supply a
`const ProviderEvent&` and an explicit `ReportingProfile`. The replay
preserves the recorded notification even if the criteria disagree.
The kernel performs no I/O or allocation and examines at most 19 decimal
digits per comparison.

## Reporting profile

Conjkit implements the near-Earth rows from the [18 & 19 SDS Spaceflight
Safety Handbook for Satellite Operators, v1.7, April 2023, Tables 5–6, p. 11](https://www.space-track.org/documents/SFS_Handbook_For_Operators_V1.7.pdf#page=15).
The [implemented profile](../core/include/conjkit/profiles.hpp) interprets
the handbook's Pc thresholds as powers of ten. Each row requires
eligibility under the corresponding upstream screen. HAC means High
Accuracy Catalog. O/O means owner/operator ephemeris.

| Product | Source | Time to closest approach | Overall miss | Pc |
| --- | --- | --- | --- | --- |
| Basic routine | HAC or O/O | 0–3 days | ≤ 1,000 m | ≥ 10⁻⁷ |
| Advanced routine | HAC | 0–5 days | No additional limit | ≥ 10⁻⁷ |
| Advanced routine | O/O | 0–7 days | Within the O/O screen (2 km × 25 km × 25 km) | No test |
| Emergency, either service | HAC or O/O | 0–3 days | ≤ 1,000 m | ≥ 10⁻⁴ |

For example, a qualifying Advanced O/O event two days away with a 137 m miss
and missing Pc matches the routine rule. Emergency reporting remains unknown.
The public criteria alone cannot predict what a provider actually delivered.

## Evidence

Keep the original message bytes, identifiers, decimal tokens, units, rounding
conventions, time conversions and revision history on the host. The
[example](../examples/replay.cpp) keeps the received bytes alongside a typed
observation. Use distinct nonzero archive keys for the primary and secondary
objects and a nonzero message key. Preserve the revision, creation and receipt
times, CDM and CAN observations, and cancellations. A false receipt flag
means the archive lacks a receipt. An alert may still have been sent.

Select `ReportingProfile::near_earth_v17(service, source)`. Store the profile's
revision, service, source and `digest()` with each result. The digest covers the
[canonical rules](../core/include/conjkit/profiles.hpp) shared by all rows.
An empty or unsupported profile fails. Supply the same profile with the upstream
eligibility decision. Omit the screen if eligibility is unknown. Actual enrollment,
orbit regime, applicability and screening geometry are the caller's responsibility.

## Time

`Instant` stores signed 64-bit nanoseconds since 1970-01-01 00:00:00 TAI.
One day contains 86,400 SI seconds. Convert source timestamps on the host.
Use `TcaWindow::point` or `TcaWindow::between` to supply the time of closest
approach. The reporting window includes both the screening epoch and
its upper time limit. A wholly past event fails the time test. A TCA
range that straddles the screening epoch leaves the time test unresolved.
A missing screening epoch or TCA leaves the time unavailable even when
the message has a receipt timestamp. An unrepresentable difference
produces `Fault::time_overflow`.

## Choosing a numeric representation

Both `Probability` and `MissMeters` have three checked factories.
Validate each returned `std::expected` before dereferencing it.

| Factory | Meaning |
| --- | --- |
| `decimal(coefficient, exponent)` | Exact value of the supplied token, coefficient × 10^exponent. The coefficient must fit a nonnegative signed 64-bit integer and the exponent an `int`. Check ranges before conversion. |
| `binary64(value)` | Reproduce a comparison using a binary64 value and a threshold rounded to binary64. |
| `enclosure(low, high)` | Closed, outward-rounded binary64 bounds on a quantity compared against the exact decimal cut. |

Use `std::nullopt` for missing data. Reject invalid input at ingestion. For
rounded fields, derive an enclosure only from a known formatting contract.
If the precision is unknown, exact replay of the displayed token still says
nothing conclusive about the hidden digits.

For instance, the binary64 literal `1e-7` lies just below the mathematical
decimal cut. Both `decimal(1, -7)` and `binary64(1e-7)` meet their respective
thresholds. The singleton `enclosure(1e-7, 1e-7)` is strictly below the decimal
cut. An enclosure from that value to the next larger binary64 number
straddles the cut and leaves the comparison unresolved.

## Interpreting results

First check the returned `Result<ReportingResult>`. A fault means replay failed.
A successful replay contains independent `routine` and `emergency` decisions.

- A failed requirement gives `Match::no`, even with other missing inputs.
- Otherwise an unresolved requirement gives `Match::unknown`.
- All required comparisons passing gives `Match::yes`.

Use `has_reason(result->emergency.unresolved, Reason::pc)` to inspect one
condition. The `failed` mask records definite failures. Both masks can be
nonempty. Conditions absent from a rule set neither mask. Replay never changes
the caller's observation. Keep physical risk assessment separate.
