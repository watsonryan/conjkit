<!--
@file index.md
@brief Entry point to the guides, with the results, assumptions and conventions they share.
@author Watson
-->

# Conjkit guides

Conjkit screens supplied trajectories for close approaches and estimates
collision probability for each one. The [README](../README.md) shows how to
build it and run each command. This page explains what the results mean,
what each family of methods assumes and where each topic is documented.

Every result depends on the supplied data, model and time interval. These
are experimental algorithms for ground research. See the
[release boundary](roadmap.md#release-boundary).

## From inputs to results

| Step | What happens | Start here |
| --- | --- | --- |
| Read | CSV, OEM, OCM and CDM files become SI values with exact epochs | [Pair inputs](pair_screen.md#trajectories-and-covariance), [OCM](ocm.md), [product readers](../io/README.md) |
| Normalize | States and covariances are frozen on one time grid. Gaps stay explicit | [Trajectories](trajectory.md) |
| Screen | Intervals where two objects come within a screening distance are bracketed | [Pair screen](pair_screen.md), [closest approach](geometry_cli.md), [all pairs](operator.md#screen-all-pairs) |
| Estimate | Each visit or window gets a probability, a count or a stated reason for none | [Choosing a quantity](advanced_pc.md), [method coverage](coverage.md) |
| Review | Messages, revisions and saved runs are compared and recorded | [Messages](messages.md), [evidence](evidence.md), [studies](study.md) |

## What a result means

Three quantities answer different questions. They are reported under
different names and are never combined.

| Quantity | Meaning | Time support | Guides |
| --- | --- | --- | --- |
| Local Pc | Gaussian mass of the relative position inside the combined hard-body disk in the encounter plane | One value for each visit | [Disk](pc.md), [Foster](foster.md), [Elrod](elrod.md), [sampled](sampling.md) |
| Expected entries | Mean number of inward crossings of the combined sphere. It can exceed one | A window | [Rates](rates.md), [Hall](hall.md), [ephemeris](ephemeris_pc.md) |
| Contact fraction | Share of jointly sampled trajectory pairs that touch anywhere in the window | A window | [Window contact](advanced_pc.md#contact-over-a-time-window), [Kepler sampling](orbital_sampling.md) |

Do not sum local Pc values to estimate the probability of any collision
across repeated visits. A missing result always carries a reason, and exit
code 4 from the command-line tool means required work is incomplete.

## What each family assumes

| Family | Assumptions to justify before use |
| --- | --- |
| Local Pc | Relative motion is nearly straight and position covariance nearly constant during the pass. Errors are Gaussian. The caller asserts independence or supplies the cross covariance. Passing the minimum relative speed does not establish these |
| Entry counts on supplied trajectories | Both paths carry 6×6 state covariance by default. A position-only model must be chosen explicitly |
| Hall counts | Two-body motion from one common-epoch Gaussian state for each object |
| Automatic selection | One common-epoch distribution for every stage. The adopted result inherits the assumptions of its stage |
| Window contact | Paths are sampled jointly, or a joint trajectory error model is supplied. Per-epoch covariance alone leaves the dependence between epochs unknown |

Several methods clip deficient variances by default, following the
corresponding CARA rule. The [covariance policy](pair_screen.md#choose-a-pc-method)
reports each change and `strict` disables it.

## Conventions

- **Units.** The numerical interfaces use SI: meters, meters per second,
  seconds and their products. Readers convert kilometers once, in decimal.
- **Time.** An instant is an integer count of nanoseconds since 1970-01-01
  TAI. UTC labels are resolved through an offset table the caller pins.
- **Frames.** Both objects use one Earth-centered inertial frame, GCRF or
  EME2000. Inputs are never rotated between frames.
- **Local axes.** RTN is radial, transverse and orbit-normal for each
  object's own state. R is the normalized position, N the normalized orbital
  angular momentum and T = N × R.
- **Covariance.** A state covariance is ordered x, y, z, vx, vy, vz. A
  position covariance stays distinct from a state covariance with zero
  velocity blocks.
- **Symbols.** R is the combined hard-body radius, TCA the time of closest
  approach, Pc a collision probability and Nc an expected entry count.
- **Visit.** One continuous interval inside the screening distance. A visit
  can hold several local minima.

[Geometry conventions](geometry.md) gives the projection in full.

## Guides by task

**Run the command-line tool**

| Guide | Covers |
| --- | --- |
| [Operator guide](operator.md) | Run the installed CLI, reuse options and review offline reports |
| [Pair screen](pair_screen.md) | Screen supplied trajectories and interpret contact, covariance and local probability |
| [Inspect and closest](geometry_cli.md) | Inspect a trajectory and find the minimum separation of a pair |
| [Choosing a quantity](advanced_pc.md) | Choose a local probability, full-window contact estimate or expected entry count |
| [Messages](messages.md) | Review a conjunction data message and track changes across one encounter |
| [OCM inputs](ocm.md) | Supported OCM inputs for trajectory screening and probability calculations |
| [TraCSS comparison](tracss.md) | Match saved fleet minima to a TraCSS CSieve answer key |
| [YAML studies](study.md) | Run an installed comparison, trace transferred risk and check saved results |

**Call a probability method**

| Guide | Covers |
| --- | --- |
| [Disk and principal axes](pc.md) | Projected collision probability |
| [Foster](foster.md) | Gaussian collision regions aligned with the projected miss vector |
| [Elrod](elrod.md) | Paired miss-aligned chords under the selected covariance policy |
| [Rates](rates.md) | Gaussian inward crossing rates, time integration and count interpretation |
| [Hall](hall.md) | Two-body encounter geometry and Hall time-reduced and integrated counts |
| [Ephemeris entries](ephemeris_pc.md) | Expected entries on a merged inertial ephemeris time grid |
| [Automatic selection](multistep.md) | All orbital stages, run conditionally on one common set of physical inputs |
| [Conditional traces](sequence.md) | Conditional ground studies, their assumptions and every retained fallback |
| [Projected sampling](sampling.md) | The fixed-size projected Gaussian study and binomial limits |
| [Kepler sampling](orbital_sampling.md) | Fixed-size joint-state sampling and continuous contact on two elliptic Kepler orbits |
| [Simple dynamics sampling](sdmc.md) | Native simple dynamics and Kepler Monte Carlo studies |
| [Numerical simulation](simulation.md) | The from-epoch perturbed numerical Monte Carlo simulator |
| [External trials](bfmc.md) | Portable external brute-force Monte Carlo trial interchange and validation |
| [Uncertainty](uncertainty.md) | Common density error and bounded covariance scale experiments |
| [Scaling](scaling.md) | Covariance sensitivity and analytic disk probability bound |
| [Credibility](credibility.md) | Gaussian credibility in two and three dimensions |
| [Ordered studies](methods.md) | Compare requested ground methods and retain their individual outcomes |
| [Method inventory](method_inventory.md) | Native method contracts and reference-only identities |

**Screen trajectories from C++**

| Guide | Covers |
| --- | --- |
| [C++ architecture](architecture.md) | Library dependencies, checked inputs, study headers and migration guidance |
| [Trajectories](trajectory.md) | Native and OEM samples on a shared TAI grid with bounded interpolation |
| [Geometry conventions](geometry.md) | Frame, covariance, geometry and study-policy conventions |
| [Screen](screen.md) | Bound separation on a curved segment or test a constant-velocity pass |
| [Refine](refine.md) | Enclose contact and stationary intervals on cubic trajectories |
| [Schedule](schedule.md) | Bounds and event reconciliation for moving screens on a shared time grid |
| [Ephemeris pair](ephemeris.md) | Screen a pair of sampled orbit ephemerides and account for gaps |
| [Fleet index](fleet_index.md) | Fleet sweep-and-prune assumptions, accounting and local measurements |
| [Candidate rescreen](rescreen.md) | Complete candidate and dispersion trajectories against a fixed fleet |
| [Shards](shards.md) | Deterministic ground fleet dispatch, verification and incomplete coverage |
| [Orbital fleet](orbital_fleet.md) | Continuous fleet screening over normalized, bounded source products |
| [Orbital shards](orbital_shards.md) | Reproduce, audit and retry complete distributed orbital pair inventories |
| [Orbital rescreen](orbital_rescreen.md) | Associate one-sided orbital visits and invalidate campaigns when their inputs change |

**Record and replay**

| Guide | Covers |
| --- | --- |
| [Reporting](reporting.md) | Reporting inputs and results |
| [Bounded reporting](bounded.md) | Bound reporting work and compare serialized traces with independent captures |
| [Evidence](evidence.md) | Persist the inputs of a run and measure preservation of labeled encounters |
| [History](history.md) | Receipt-cutoff replay, revision history and ambiguous minimum association |
| [Ground replay](ground.md) | Installed replay, supported input contract, independent bounds and release limits |
| [Replay study](replay_study.md) | A deterministic synthetic replay, omission detection and successful retry |

**Check the results**

| Guide | Covers |
| --- | --- |
| [Verification record](verification.md) | Reproduce the offline builds, installed consumers and separate numerical experiments |
| [Method coverage](coverage.md) | Method coverage, acceptance criteria and unresolved numerical comparisons |
| [Test inventory](test_inventory.md) | Tests registered by the CLI preset, generated from the build |
| [Validation tools](../validation/README.md) | Check the native Pc2D calculation against independent mathematics and external evidence |
| [Performance](performance.md) | Measured costs of a sparse linear replay and a deliberately damaged worker result |
| [Roadmap](roadmap.md) | Each work package, its implemented code and remaining acceptance evidence |
| [Review ledgers](verification/141560e.md) | The 141560e record, its [checklist](verification/141560e_checklist.md) and the earlier [ground review](verification/ground_review.md) |
