<!--
@file CHANGELOG.md
@brief Changes in each release and on the development branch since the last one.
@author Watson
-->

# Changelog

## Unreleased

These changes are not source compatible with 0.4.0. The package declares
compatibility within a minor version, so they belong in the next minor release.

### Added

- Commands to screen two trajectories, a catalog or a whole fleet, compare a
  proposed trajectory, inspect a file, find a closest approach, review a CDM
  and its revisions, and compare fleet minima with a TraCSS answer key.
- Contact over a time window from jointly sampled trajectories or a joint
  trajectory error model.
- Position-only covariance carried through normalization, local Pc, studies
  and fleet reports, with an explicit choice of ephemeris error model.
- CARA covariance policies across the plane, orbital and sampling methods,
  with a strict mode that disables clipping.
- Spacecraft identity checks before trajectories are compared or screened.
- `multistep::Study::covariance_basis`, so a native study keeps each covariance
  in its RTN axes and matches the decoded-message path.
- `conjkit::trajectory_readers` for CSV and OCM trajectories.
- `<conjkit/pair_geometry.hpp>` and `<conjkit/fleet_minima.hpp>` for nominal
  separation, closest approach and every local minimum of a pair or fleet.
- `pair_screen::change`, registry category names and views, and stable names
  for pair-screen estimators and diagnostics.
- A standalone build of the command-line tool against an installed package.
- `tools/baseline.py`, `tools/doc_links.py`, `tools/test_inventory.py` and
  `validation/fetch_cara.py`.

### Changed

- The decoded-message overloads of `multistep::run`, `density_driver` and
  `density_from_cdm` are declared in `<conjkit/io/multistep.hpp>` and built in
  `conjkit::cdm_multistep`.
- The two-product overload of `ephemeris_pc::evaluate` is declared in
  `<conjkit/io/ephemeris_pc.hpp>` and built in `conjkit::oem_ephemeris_pc`.
- State epochs must increase strictly across all segments of an ephemeris.
- Each directory declares its own libraries and tests. Eight tests have
  descriptive names and keep their review case ID as a label.
- `docs/index.md` is the guide overview. The fleet index guide is
  `docs/fleet_index.md`, and the review checklists are in `docs/verification`.

### Removed

- Burn simulation, the CDM trial calculator and the impulse and free-drift
  interfaces. Supply trajectories with maneuvers already applied.
- Two-body trajectory Pc.

## 0.4.0 - 2026-12-19

First public release, under the BSD 2-Clause License.
