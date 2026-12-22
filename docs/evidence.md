<!--
@file evidence.md
@brief Persist the inputs of a run and measure preservation of labeled encounters.
@author Watson
-->

# Evidence and cutoff replay

## Freeze the run

A [run manifest](../assessment/include/conjkit/manifest.hpp) records which inputs
were available at the receipt cutoff and when the run expires. The cutoff
is inclusive and expiration is exclusive. Use TAI nanoseconds for both.

Archive each artifact's original bytes, SHA-256, nonzero key, subject
(zero for global applicability), first receipt and closed validity period.
Each of the 14 families needs an artifact. Hash an explicit empty set for
an intentionally empty category. Archive each revision separately.

For a new run, `manifest::admit` requires a `Revision` for every input.
Supply a nonzero revision ID, producer digest, trusted first receipt and
the applicable parent, trial or execution IDs. Creation must precede or
equal receipt and receipt must precede or equal the cutoff. A cancellation
or supersession received by the cutoff disqualifies that revision. Later
notices have no effect on the run.

Save the full [binary string](../assessment/evidence/manifest.cpp) from `manifest::encode`,
including embedded zeros. Version 2 uses `conjkit-run-v2` followed by LF.
An archive with no revisions uses `conjkit-run-v1` and LF. Mixing versions
within one run fails.

- The next three big-endian 64-bit words give cutoff, expiration and record
  count. All times use signed two's complement.
- Rows sort by family and key. Each starts with the one-byte kind, five
  big-endian 64-bit words (key, subject, receipt, start and end of validity)
  and 32 digest bytes.
- Version 2 adds 82 bytes per row for the revision ID, creation time,
  producer digest, role, parent, trial, execution, retirement tag and
  retirement receipt.
- The last 32 bytes hold the SHA-256 digest of all preceding bytes.
  `manifest::decode` checks the digest, canonical order and input fields.

Use `digest::sha256(*encoded)` as the [fleet snapshot context](shards.md).
Conjkit [computes](../core/digest.cpp) the SHA-256 digest defined in
[FIPS 180-4](https://csrc.nist.gov/pubs/fips/180-4/upd1/final).
A checksum detects changes against an independently stored value.
Authenticate the archive and the origin of its inputs separately.

Call `manifest::check` on each earlier review when new inputs arrive.
The check compares global and per-object artifacts intersecting the
event window. Each family must cover both objects throughout that window.
A gap as small as one nanosecond is visible. A current result says only
that these declared dependencies match and both runs remain in date.
Object IDs, coverage claims and the dependency inventory need external
verification.

## Measure retention

Pass the same population digest and cutoff to both sides of
[`audit::compare`](../assessment/include/conjkit/audit.hpp). This digest describes the
common input domain and exclusions. The two program builds and policy
hashes may differ. Retain all events before probability filtering.

- Match ordered primary and secondary IDs and closed time intervals
  within the declared nanosecond tolerance. Record the full relation.
- Count a match toward recall only if both sides have exactly one partner
  and corresponding earliest and latest endpoints agree within the
  endpoint tolerance. The latter defaults to the gap tolerance. A wider
  observed bracket can still appear in the graph as an uncertain association.
  Count splits, merges, extra candidates and missing labels independently.
  Empty labels have undefined recall.
- Check delivered emergencies, planning escalations and actions against
  each label. A response at its deadline is late. Future actions are
  invalid at the comparison cutoff. When the deadline has passed,
  ambiguous matches cannot establish a timely response. Bind the same
  nonzero notification ID, revision and receipt instant to each required
  action and label. Unbound responses and responses preceding receipt
  cannot receive credit.
- `complete()` rejects unnecessary planning escalations and unverified
  deadline responses. The compatibility comparison tolerates extra
  resolved, non-planning candidates.

Use `audit::verify` for acceptance. Supply an explicit one-to-one
`Rules::mapping` between local and reference encounter IDs, both width
and endpoint limits, and the count of unassessed intervals including
non-alerts. A map cannot resolve an ambiguous time graph. A strict
report rejects extras and uncovered intervals. It records precision
over observations and recall over labels, each undefined with an empty
denominator. Work bins count observations by earliest TCA and attempts by
action instant. Their origin is the minimum representable TAI instant.

A trigger identifies the provider, notification, revision, creation and
effective receipt. Copy the first invalidation time from the independently
replayed history. A canceled revision cannot support an action. A valid
response satisfies receipt ≤ action ≤ cutoff and action < deadline, and
precedes any supersession, cancellation or expiration. A missing response
is pending while the deadline is open, then overdue. A local plan without
an acknowledgment cannot discharge the notification duty. Retries
can satisfy that duty. A previously invalid attempt remains in the
strict report and prevents an unqualified pass.

## Typed probability records

`evidence::Record` schema 3 binds the run, scenario, event, horizon,
predicate, method and model to their actual provenance and receipt time.
Declare expected scopes separately. A provider observation, a local result
and an external reference trace have different origins. Preserve the
original notification even when a local estimate is smaller.

- `pc::Estimate` enters the plane callback as a point. A quadrature delta
  does not enclose the probability. The originating `multistep::Result`
  retains the full engine result or typed error for each attempted stage.
- `rates::Evidence` records Nc and the conditional entry bound. An
  assumed single-entry or Poisson interpretation can add a point. Neither
  quantity certifies overlap, which also includes initial occupancy.
- The selector retains each callback status, the attempted stages and
  the adopted code. `evidence::from_trace` carries the adoption into a
  local record, keeping counts and statistical limits distinct. An empty
  legacy optional records a missing result. Preserve the original trace
  for diagnostic proxies, superseded stages and applicability flags.
- Full-window overlap proof uses `sequence::Code::independent_enclosure`
  (60), an ephemeris interval including both endpoints, an independent
  source and an `Enclosure` value. The selector never emits this code.
  Reissue earlier test records that used a plane or integration code
  only after verifying the original derivation and domain.
- `evidence::assess` checks the scope before calling `assessment::evaluate`.
  A high point estimate and a delivered emergency can each trigger escalation.
  To establish that probability is below a threshold, supply an applicable,
  independently derived numerical enclosure. Statistical limits alone
  cannot establish clearance under this policy.

For native [study results](../study/include/conjkit/study/results.hpp), use
`Row::measurement()` to distinguish Pc, expected entries, an upper bound
and a sample fraction. `study::assess` no longer accepts raw doubles.
Use a `study::CollisionProbability` threshold with either of these inputs.

- Gather `study::DiskPoint` values from `Row::disk_point()` and call
  `study::assess(cut, points)` to check circular estimates for disagreement.
  A different pair, scenario, visit, radius or variance floor prevents comparison.
- Pass a `study::Support` record to `study::assess(cut, support)` for planning
  and post-execution decisions. These require an independent overlap bound.

## Review candidate evidence

Use `audit::review` with an independently declared set of nominal and
dispersion IDs. Attach each result to the run digest. Check date, geometry,
secondary risk, reconstruction, an upper probability limit and the separate
workflow flags. Missing or duplicate scenarios, expired results, a changed
run or unsupported probabilities prevent a clean review. A Monte Carlo
point fraction alone cannot supply the requested upper confidence limit.
A scalar `Variant::post_pc_upper` can flag excess risk. To establish
readiness, supply `Review::scopes` for the required variants and attach an
independently derived enclosure in each `Variant::support`. Each record
must cover the overlap predicate throughout the requested horizon.
An upper endpoint equal to the limit
satisfies the inclusive post-maneuver comparison. A straddling interval
leaves review unresolved. The caller must validate the derivation of any
independent bounds. A matching identity alone cannot certify the model.
`ready_for_review()` grants no maneuver or release authority.

## Exact scope in schema 3

A local disk projection cannot establish overlap probability throughout
a closed TAI interval. Keep the request in `Record::requested` and read
the adopted stage's actual `scope`, `quantity` and `predicate` separately.
The ground replay pins its independent enclosure producer through
`Policy::enclosure_provenance`. An empty value leaves review unresolved.
All model, dependence, transport, option and assumption digests must bind
the relevant inputs. Both trajectory revisions and the ordered pair are
mandatory. Several fields may use a single manifest digest when it binds
every one of those inputs.

- A plane has an origin and a closest approach offset. It has no duration.
  A Hall analytical reduction uses all real times under the approximation.
  A finite integral preserves its exact original binary64 offsets and a
  checked outward nanosecond bracket. Use the offsets for scientific
  comparisons. The bracket only encloses them for indexing. Strict joins
  require the same origin on each piece, ordered nonoverlapping interiors
  and the exact outer bracket. Two disjoint pieces can share a rounded
  nanosecond. Missing integrated offsets, contradictory estimator codes and
  incompatible trajectory providers leave the record diagnostic.
- A substitution keeps the chosen reduction domain. `Record::adopted`
  preserves code 36 and `Record::attempts` retains the integral separately.
  Point estimates and upper bounds for entry probability depend on the
  selected model. Neither accounts for initial occupancy.
- Read `sequence::Trace::reasons` in discovery order. A nonempty
  `resolved_by` identifies the successor that overcame a local limitation.
  Shared input warnings remain open even if a sample met its target.
  An independent enclosure cannot inherit selector attempts or reasons,
  even if marked resolved.
- Build an external request from a separately authenticated BFMC roster.
  Include the scenario, both revisions, the exact trial domain, selected
  confidence and the product hash. Use `bfmc::requested` and
  `evidence::matches` before joining evidence. A diagnostic
  `ephemeris_pc::compare` has no authority to match an event or manifest.

`evidence::encode` emits version 3 JSON with integer times and large counts
stored as strings. A previous record or a callback without an actual
domain remains diagnostic. A current independent overlap enclosure on
the exact requested interval is required for a negative comparison.
The planning trigger uses a closed lower threshold and the post-maneuver
requirement uses a closed upper threshold. A point at the threshold can
escalate planning without satisfying a proof requirement.
