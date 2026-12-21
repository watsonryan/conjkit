<!--
@file roadmap.md
@brief Map each work package to implemented code and remaining acceptance evidence.
@author Watson
-->

# Project roadmap

The [current regression suite](verification.md) covers supplied trajectories,
window contact estimates and fleet screening. The earlier
[141560e review](verification/141560e.md#r13--evidence-by-acceptance-case)
records 56 passes in 58 acceptance cases. External numerical agreement
and Monte Carlo row 45 failed. Two other Monte Carlo rows lack complete
trial counts. The [checklist](verification/141560e_checklist.md)
also identifies tests that require the missing original harness.

| Package | Implemented and exercised locally | Open implementation or evidence |
| --- | --- | --- |
| WP00 · Reporting | [Typed SI, TAI and v1.7 replay](reporting.md), immutable delivery flags | Validate additional profiles, enrollment and provider delivery conventions independently |
| WP01 · References | [Independent decoding and trace capture](../validation/engine.md), raw and adjusted comparisons, GNU Octave replay | Resolve the [observed analytical differences](verification.md#full-octave-comparison) and exercise remaining branches |
| WP02 · Products | [KVN and XML subsets](../io/README.md), [OCM](ocm.md), checked epochs, spacecraft identity and [3×3 or 6×6 covariance](trajectory.md) | More provider schemas, authoritative Earth orientation and frame generation, validation on operational messages |
| WP03 · Geometry | [Exhaustive linear scans](screen.md), [cubic refinement](refine.md), [rotating volumes and impulse boundaries](schedule.md) | Independent bounds on interpolation, motion and attitude for each real data source, physical event uniqueness across gaps |
| WP04 · Planar Pc | [Disk and principal square](pc.md), [Foster](foster.md) and [Elrod](elrod.md), [compensated state projection](geometry.md#encounter-projection) | Investigate reference rounding, branch differences, fallbacks and error bounds |
| WP05 · Ground studies | [Typed catalog](methods.md), [orbital selection](multistep.md), [ephemeris counts](ephemeris_pc.md), [joint trajectory sampling](advanced_pc.md#contact-over-a-time-window), correlation, credibility and maxima | Resolve [external comparison gaps](coverage.md) and verify SDK-specific defaults, trial streams and external record formats |
| WP06 · Fleet | [All-pairs screening](operator.md#screen-all-pairs), [synthetic TraCSS comparison](tracss.md), [index](fleet_index.md), [work partitions](shards.md) and [run inventories](evidence.md) | Compare against official TraCSS inputs and answer keys when available. Measure dense workloads and worst-case latency |
| WP07 · System evidence | [Labeled stress replay](replay_study.md), [supplied trajectory variants](rescreen.md), [required review evidence](evidence.md) | Independently labeled histories with actual notifications, externally reconstructed trajectories, coordinated dispositions and adverse-event review |
| WP08 · Restricted build | [Bounded reporting](bounded.md), portable traces, static frame and archive checks, simulated deadline faults | Target toolchain, full stack and memory bounds, measured worst-case execution time, hardware fault injection and trace comparison |

## Open numerical comparison

- The [forced Pc2D comparison](verification.md#high-precision-diagnostics)
  matches 53 of 53 independent calculations and 3 of 53 workbook values
  at 10⁻¹² relative tolerance.
  [Automatic selection](verification.md#full-octave-comparison) matches
  32 of 53 values and all 212 threshold decisions. A claim about MATLAB
  execution requires a [capture from MATLAB](../validation/release.md).
- Of three [correlated 3D cases](verification.md#correlated-3d-counts),
  all three agree with direct nonlinear integration and one agrees with
  CARA in Octave within 0.1%. More cases would help establish where the
  two calculations diverge.
- [Row 45](coverage.md#monte-carlo-precision) failed the fixed-reference check.
  The [weighted cross-check](../validation/rare_event.md) estimates the
  probability under the native model. Its interval cannot establish the
  archived time window or stopping rule. Rows 41 and 42 remain unscored.
  A new campaign needs its own model, seeds, budget and stopping rule.

## Release boundary

A screen covers the supplied trajectories, volume and interval. Missing
states, failed calculations, ambiguous associations and incomplete histories
remain explicit. Operational use requires validated inputs, independent
review, a mission policy and authority outside this library. Neither the
ground studies nor the restricted replay authorize a maneuver.
