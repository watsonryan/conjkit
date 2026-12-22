<!--
@file ground.md
@brief Installed replay, supported input contract, independent bounds and release limits.
@author Watson
-->

# Review one short encounter against a protected catalog

[`ground::replay`](../study/include/conjkit/ground.hpp) audits one CDM and
checks each required alternative against every secondary. It returns
an error or an owning study. Check `ready_for_review()` before forwarding
the study. A completed run can still have gaps, stale inputs or unresolved
findings. No result authorizes a command.

To compare propagated paths alone, use the [study interface](study.md).

## Run the installed example

After [installing the host libraries](../README.md#use-the-installed-package),
build the example from the source directory.

```sh
cmake -S examples -B build/examples -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build build/examples --target ground_replay --parallel 2
build/examples/bin/ground_replay examples/synthetic.cdm
```

Use `find_package(conjkit CONFIG REQUIRED)` and link `conjkit::study`
(host builds only). The [example](../examples/ground_replay.cpp) creates
[synthetic CDMs and LINEAR OEMs](../examples/ground_cases.hpp), converts
km to SI and normalizes each catalog separately. The caller owns file I/O,
assumptions and external workflow records.

## Required inputs

1. **Snapshot.** Freeze the fourteen [manifest families](evidence.md).
   Bind the global catalog including non-alerts, nominal ledger identity
   and SHA-256 of the selected KVN bytes for covariance. Record revisions,
   receipts, validity and error models. The caller must establish catalog
   completeness, producer authenticity and validity of error bounds.
2. **Geometry.** Use one protected ID, one event per secondary, a common
   [TAI grid](trajectory.md), per-interval shapes, explicit work limits
   and positive worker width. Each endpoint must contain the same combined
   hard-body sphere after dimension error. Supply externally propagated
   [candidates](orbital_rescreen.md), at least one dispersion and a
   reconstruction per candidate. Declare identities independently of workers.
3. **Deliveries.** Assign unique archive IDs. Keep original bytes, provider,
   roles, revision, creation, receipt, optional expiration, screening
   evidence, reporting profile and UTC table. Retain earlier revisions
   and duplicate deliveries. Each object's international designator and
   inertial frame must agree with the nominal ledger. The selected TCA
   must fall in the clipped horizon and coincide with an original sample
   on both tracks. SI states must agree exactly by default. For independent
   estimates, set `Policy::association` to the inclusive Euclidean position
   and velocity residual limits in meters and meters per second.
4. **Calculation.** Declare independent errors or an SI primary-to-secondary
   Cartesian cross block. Leave CDM covariance unscaled. Set the analytical
   stages (automatic, forced or prevented), integration sample budget,
   planning and post limits, deadline and maximum provider time discrepancy.
   The selector recomputes the plane estimate and retains its trace.
   `Policy::covariance_policy` defaults to `cara`. The default
   [velocity check](multistep.md) stops after the plane and requires review
   if either CDM object has all zero velocity variances or an all-zero
   position–velocity block. The [synthetic replay](../examples/ground_cases.hpp)
   sets `velocity_check` to `diagonal` because its model assumes independent
   position and velocity errors.
   Ground replay requires a selected plane estimate, zero TCA correction
   and no unresolved warnings for readiness. Other methods require review.
5. **Independent evidence.** Bind once with `ground::prepare(request)`
   and call `prepared->scope(event, scenario)` for every duty, including
   non-alerts. Use `ground::scope(request, event, scenario)` for a single
   lookup. Replay rechecks every request. Each full interval needs an
   independent [overlap enclosure](evidence.md#typed-probability-records)
   matching provenance, validity and domain. Changed controls, states,
   delivery history through cutoff, policy, grid, UTC table, obligations,
   model or estimator require new evidence. Local counts cannot prove low risk.
6. **Audit.** Supply independent truth, explicit local-to-reference ID
   mapping, maximum bracket width and endpoint errors, acknowledgments,
   review time and latest inventory. External nominal packets require
   an exhaustive [worker report](orbital_shards.md). Missing, unverifiable
   or inconsistent jobs block review. [Measured costs](performance.md)
   include independent local screening.

The prepared index owns lookup metadata. `prepared->stats()` counts
bindings and logical bytes in the canonical manifest and selected messages,
excluding internal copies and solver work.

## Interpret the result

Inspect `campaign`, `currency`, `calculation.trace`, `history`,
`assessment`, `observation`, `audit`, `unassessed` and each secondary's
`findings`. `ready_for_review()` means the package can go to a human.
High nominal risk can coexist with complete alternatives. Extra visits,
unresolved timing, missing bounds, changed dependencies or a new
alternative contact block readiness. Multiple alert duties and other
motion or covariance profiles need separate analysis.

The selected pair needs one confirmed visit and one interior minimum
of the nominal interpolant. Physical bounds must prove
decreasing range before the TCA bracket and increasing range after it.
Replay rounds endpoints outward to TAI nanoseconds.

A connected bracket can hide several minima. On each slab intersecting
its interior, Bernstein hulls with rounding errors enclose relative cubic
\(r\) and its first two derivatives in normalized time. Replay requires
\(r'\cdot r'+r\cdot r''>0\), half the second derivative of squared range.
Hermite joins preserve velocity. At linear joins the left range derivative
must be nonpositive or the right nonnegative, using chord velocities.
These sufficient tests exclude an intervening maximum. Conservative
bounds can leave a unique minimum unresolved. Position and velocity
bounds alone cannot guarantee uniqueness for all perturbed paths.

A separate screen at twice the physical radius supplies
a conservative distance lower bound. Potential overlap, high local
estimates or delivered CANs can escalate. Straddling a threshold remains
unresolved even during escalation. The response audit requires a unique
associated notice, independently labeled deadline and timely linked action.

## Independent fixture calculations

The [ground tests](../tests/ground.cpp) use opposed 7,500 m/s tracks
over ±10 ms. Squared range \(d^2+(15000t)^2\) has its minimum at
2024-02-29 00:00:01 UTC (1709164838000000000 TAI ns). For \(d=250\) or
5 m, a 400 m screen and 1 µs target give ±611 ns. Moving 1,500 m away
from object 2 clears object 3. Moving 3,000 m introduces a visit.

The labels assume independent linear Gaussian errors for every pair
and alternative, relative position deviations (30, √20, 31) m, velocity
deviations √2 m/s and a 10 m radius.

* At ≥250 m radial separation, overlap requires ≥230 m initial radial
  error or ≥1,000 m/s radial velocity error in magnitude. Two-sided
  Gaussian exponential and union bounds give less than 10⁻¹¹.
* At 5 m the 2 m cube centered on zero error lies inside the sphere.
  Volume times minimum joint density exceeds 10⁻⁴.
* Over 1 µs, normalized tangential displacement \(0.015u(1-u)(1-2u)\) m
  vanishes at 0, 500 and 1,000 ns. Changing a linear radial slope from
  +0.3 to −0.3 m/s yields two minima about 666 ns apart. Both cases
  require review at 1 µs and 5 ns. The single crossing remains eligible.

## Migration

Rebuild host clients for v2. Version 1 manifests round-trip unchanged,
but every new `Input` requires `manifest::Revision`. Mixed inputs fail.
Follow [`ground_cases::freeze`](../examples/ground_cases.hpp).

* Give each nominal and replacement product its own ephemeris row with
  object, revision, role, producer, trusted first receipt, creation,
  full support interval and `Track::product` digest. The global row binds
  the nominal ledger. Synthetic products need UTC header, originator,
  normalized digest and empty raw bytes. Archived bytes must match decoded data.
* Use `ground::offset_digest`, `ground::screening_digest` (including nominal
  geometry and numerical limits) and
  `ground::radius_digest(*message.hbr_m, request.nominal.volume_profile)`.
  Regenerate arbitrary radius hashes. Bind covariance to CDM creation,
  receipt, revision and originator digest.
* Link candidates to the same object's nominal revision, dispersions to
  candidates and distinct trials, and reconstructions to candidates and
  measured execution IDs on that object. Coordinates may coincide.
  `manifest::admit` permits planning without reconstruction. Replay
  requires all three roles.
* Require creation ≤ receipt ≤ cutoff. Predictions may extend beyond
  the cutoff. Expiration is exclusive. Cancellation and supersession apply at
  receipt, preserving earlier snapshots. Reassess with a later inventory.
  Retirement invalidates affected comparisons even when both manifests
  agree. A refused `prepare`, `scope` or `replay` returns a
  `ground::Failure`. Its `reason` is the stage that stopped. Its `cause`
  holds what the component of that stage reported: the `manifest::Issue`
  with the rejected IDs for a revision or lineage fault, the line and
  message of a CDM that does not parse, or the error of the screen, the
  history, the probability study, the assessment or the audit. The cause
  is empty when the stage refused on its own check. `cause_name` gives its
  identifier for a log.
* Set `Policy::enclosure_provenance` and use
  `sequence::Code::independent_enclosure` only for a full-window overlap
  enclosure. Record creation and receipt after or at the last input
  and by cutoff. Keep local estimator codes separate.
  `Review::calculated` lies between cutoff and assessment, defaulting to
  assessment. Retrospective calculations cannot supply historical evidence.

Host and reporting clients use `conjkit::MissMeters` and `canceled`
on `ProviderObservation` and `audit::Trigger`. Units are unchanged.
