<!--
@file CHANGELOG.md
@brief Changes in each release.
@author Watson
-->

# Changelog

## Unreleased

### C++ migration

- Rebuild consumers against the new public layouts. Use `fleet_minima::Search::make`
  for a checked index and inspect `Batch::error` after a single-call search.
  Only equal, explicit group labels suppress pairs.
- Link probability and assessment explicitly when using them with screening.
  Geometry, product decoders and provenance now have separate library targets.
  See the [C++ migration guide](docs/architecture.md).
- Obtain a `RunSummary` from `study::execute`. It is no longer an aggregate.
  Reconciliation requires the original preparation or a copy of it.
- Use strict floating-point compilation for measurement headers. The floor
  and covariance policy validators now require the probability library.

### Changes

- Added checked pair-analysis factories and focused study headers. The original
  pair request interface and study umbrella header remain available.
- Normalized RTN covariance before Hall evaluation. Disk and sampling estimates
  keep their own covariance requirements in mixed-method comparisons.
- Checked radii and derived conservative box bounds before pruning fleet pairs.
  Reconciliation now detects missing optional attempts and mismatched results.
- Shared one linear classifier across indexed screening and exhaustive replay.
  Added a [phase benchmark](docs/performance.md#screening-and-verification).
- Refresh CLI revision information during incremental builds. CI now compiles
  individual installed headers and runs threaded CLI checks under sanitizers.

## 0.4.0

First public release, under the BSD 2-Clause License. The release date is
set when the version is tagged.

### Library

- Local collision probability on an encounter plane: disk, principal-axis,
  Foster and Elrod integrals, projected sampling and covariance scaling.
- Expected inward entries: instantaneous rates, Hall reductions and integrals,
  and counts along supplied trajectories.
- Contact over a time window from jointly sampled trajectories or a joint
  trajectory error model.
- Automatic selection across the plane, orbital and sampling stages, with
  every stage's evidence retained.
- Trajectory normalization on one time grid, pair and fleet screening,
  closest approach and every local minimum of a pair or fleet.
- Readers for CDM and OEM messages and for CSV and OCM trajectories, and
  adapters from decoded messages to the numerical methods, all in
  `conjkit::io`. The probability methods read no message format.
- One installed library per domain: `conjkit::probability`,
  `conjkit::screening`, `conjkit::trajectory`, `conjkit::io`,
  `conjkit::assessment`, `conjkit::study`, `conjkit::encounter` and
  `conjkit::digest`, with `conjkit::types`, `conjkit::reporting` and
  `conjkit::core` for the restricted reporting build.
- CARA covariance policies across the plane, orbital and sampling methods,
  with a strict mode that disables clipping.
- Reporting rules, evidence records and replay of supplied histories.

### Command-line tool

- `screen`, `pc`, `catalog`, `compare-trajectories`, `inspect` and `closest`
  for trajectories. `cdm` and `history` for messages. `fleet` and
  `benchmark tracss` for all pairs. `validate`, `run`, `compare`, `assess`,
  `verify` and `render` for YAML studies.
- The tool builds with the library or on its own against an installed package.

### Changes from earlier snapshots

Commits before the tag carried the same version number. Compared with those:

- The decoded-message overloads of `multistep::run`, `density_driver` and
  `density_from_cdm` are declared in `<conjkit/io/multistep.hpp>`.
- The two-product overload of `ephemeris_pc::evaluate` is declared in
  `<conjkit/io/ephemeris_pc.hpp>`.
- The package installs 11 targets in place of 52. A component such as
  `conjkit::pc`, `conjkit::multistep` or `conjkit::oem_trajectory` is no
  longer a target. Link the library of its domain, for example
  `conjkit::probability` or `conjkit::io`. Headers are unchanged.
- `methods::registry()` lists executable methods only. The published
  description of each method and the 21 reference identities moved to
  `<conjkit/catalog.hpp>` in the study service: `catalog::descriptions()`,
  `catalog::description()`, `catalog::references()`,
  `catalog::find_reference()`, `catalog::name()` and `catalog::cara_revision`.
- `methods::Method` has no reference enumerators and `methods::Entry` keeps
  only identity and dispatch fields. `methods::Family`, `Access`, `Input`,
  `Workspace`, `Comparator`, `executable()` and `references()` were removed.
- A study requests a reference identity through `study::Method::reference`.
- The probability methods take the combined radius as `HardBodyRadius`
  from `<conjkit/radius.hpp>` in place of a `double`. Brace the value at
  the call, for example `pc::disk(plane, {30.})`.
- `pc::PrincipalOptions::mode` is a `pc::PrincipalMode` with a named rule in
  place of an integer. `PrincipalMode::from_cara()` and `cara()` convert
  CARA's integer, which a YAML case still uses.
- `study::Product` holds its archive record privately. Read it with
  `metadata()` or `product->field`, and change it with `rebind()`, which
  repeats the factory's checks. A field can no longer be assigned after
  the product is created.
- Every public error type has `error_name()`, which gives a stable identifier
  for each value. `error_of(result)` in `<conjkit/errors.hpp>` hands the
  error of a failed result to a caller with another value type.
- The pair and fleet results give the cause of an unavailable interval,
  time of closest approach or estimate as a `pair_screen::Reason` in place
  of text: `Gap::reason`, `Visit::tca_reason`, `pc_reason` and
  `plane_reason`, `Estimate::reason`, `LocalMinimum::covariance_reason` and
  `pc_reason`, `fleet_minima::Minima::pc_reason` and
  `fleet_minima::Issue::reason`. `Reason::none` replaces the empty string.
  `reason_name()` returns the identifier that reports print, which is
  unchanged, and `find_reason()` reads one back.
- `study::prepare`, `Product::from_oem`, `from_native` and `rebind` return
  `std::expected<T, PreparationIssue>`, named `study::Checked<T>`, and no
  longer take a pointer to an issue. Read the field, object and epoch of a
  rejection from `result.error()`. An issue compares equal to a
  `study::Error` when that error is its reason, so
  `result == std::unexpected(Error::invalid_input)` still compiles.
  `PreparationIssue::reason` is an `Error` and no longer optional.
- `trajectory::normalize` and `normalize_mixed` return
  `std::expected<Ledger, trajectory::Issue>`. The issue gives the reason,
  the ID of the source at fault and, for a rejected join, the boundary
  epoch with the size of the break and its allowance. It replaces
  `BoundaryIssue` and the `Request::issue` pointer, and compares equal to a
  `trajectory::Error` when that error is its reason.
- `ground::prepare`, `scope` and `replay` return
  `std::expected<T, ground::Failure>`. A failure gives the stage that
  stopped as its `reason` and, as its `cause`, what the component of that
  stage reported, including the `manifest::Issue` that the removed
  `Request::issue` pointer used to receive. `cause_name()` names the cause.
  A failure converts from a `ground::Error` and compares equal to one when
  that error is its reason.
- `pair_screen::evaluate` returns `std::expected<Result, pair_screen::Failure>`
  and the tile functions return `std::expected<T, tiles::Failure>`. Each
  failure is a variant of the component's own error and the error of the
  screen or scheduler it runs, and for the tiles the `trajectory::Issue`
  of a rejected source. An unsupported floating-point environment is
  reported as `schedule::Error::unsupported_environment` and no longer as
  `screening_failure` or `invalid_plan`. A source whose samples exceed the
  interval limit is reported as its issue and no longer as `budget`.
- `rescreen::BoundedFailure` gained `shards::Error`. A bounded rescreen with
  local workers returns the failure of a worker in place of
  `worker_failure`.
- The scheduler's interval arithmetic no longer throws inside its own file.
  It records an operation that has no finite enclosure, and each entry
  point tests that record before it uses a result. A slab or an error bound
  whose arithmetic leaves the binary64 range is reported exactly as before.
- `--explain` chooses its advice from the kind of failure, set where the
  failure is raised, and no longer from words in the message. An invalid
  option value gets usage advice.
- `benchmark tracss` rejects a saved fleet record whose `pc_reason` is not a
  published identifier.
- The OCM reader and the benchmark key reader convert numbers under the
  classic locale. A process locale with a decimal comma no longer makes
  them reject a valid number.
- Every preset treats a compiler warning as an error, with `-Wshadow` and
  `-Wfloat-conversion` added. `CONJKIT_WARNINGS_AS_ERRORS=OFF` turns it off.
- New presets: `tidy` checks the library sources with clang-tidy, `fuzz` builds
  a libFuzzer target for each decoder and `coverage` reports the lines the
  tests execute. The saved fuzz inputs are replayed in every test run.
- `multistep::Study` gained `covariance_basis`, which changes its layout.
- State epochs must increase strictly across all segments of an ephemeris.
- Burn simulation, the CDM trial calculator, the impulse and free-drift
  interfaces and two-body trajectory Pc were removed. Supply trajectories
  with maneuvers already applied.
