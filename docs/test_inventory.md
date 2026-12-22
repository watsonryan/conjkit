<!--
@file test_inventory.md
@brief Tests registered by the CLI preset, generated from the build.
@author Watson
Regenerate with python3 -B tools/test_inventory.py build/presets/cli > docs/test_inventory.md
-->

# Test inventory

The CLI preset registers 98 tests: 83 library tests and 15 process tests.
The release and validation presets register the library tests alone.
`cli.test_inventory` fails when this file differs from the build.

## Library tests

| Test | Labels |
| --- | --- |
| `conjkit.analysis` | — |
| `conjkit.assessment` | — |
| `conjkit.audit` | — |
| `conjkit.bfmc` | review_regression |
| `conjkit.bounded` | — |
| `conjkit.catalog` | — |
| `conjkit.conditional` | review_regression, study |
| `conjkit.contracts` | — |
| `conjkit.coverage_report` | — |
| `conjkit.credibility` | — |
| `conjkit.diagnostics` | — |
| `conjkit.digest` | — |
| `conjkit.doc_links` | — |
| `conjkit.elrod` | — |
| `conjkit.encounter` | — |
| `conjkit.ephemeris` | — |
| `conjkit.ephemeris_pc` | review_regression |
| `conjkit.error_names` | — |
| `conjkit.evidence` | review_regression |
| `conjkit.fleet` | — |
| `conjkit.foster` | — |
| `conjkit.grid` | f4.grid, review_regression |
| `conjkit.ground` | — |
| `conjkit.hall` | — |
| `conjkit.history` | — |
| `conjkit.index` | — |
| `conjkit.io` | — |
| `conjkit.io.transport` | — |
| `conjkit.io.units` | f5.units, review_regression |
| `conjkit.manifest` | — |
| `conjkit.methods` | — |
| `conjkit.multistep` | review_regression |
| `conjkit.numerics` | — |
| `conjkit.orbital_fleet` | — |
| `conjkit.orbital_rescreen` | — |
| `conjkit.orbital_sampling` | — |
| `conjkit.orbital_shards` | — |
| `conjkit.pc` | — |
| `conjkit.plane_edges` | f9.edges, review_regression |
| `conjkit.preparation_scaling` | review_regression, scale.preparation |
| `conjkit.probability` | — |
| `conjkit.profile_digest` | — |
| `conjkit.rates` | review_regression |
| `conjkit.readers` | — |
| `conjkit.refine` | — |
| `conjkit.replay_linkage` | f5.link, review_regression |
| `conjkit.reporting` | — |
| `conjkit.rescreen` | — |
| `conjkit.revisions_141560e` | review_regression |
| `conjkit.sampling` | — |
| `conjkit.scaling` | — |
| `conjkit.schedule` | — |
| `conjkit.scope_141560e` | review_regression |
| `conjkit.screen` | — |
| `conjkit.sdmc` | — |
| `conjkit.sequence` | review_regression |
| `conjkit.shards` | — |
| `conjkit.simulation` | — |
| `conjkit.sphere_checks` | review_regression |
| `conjkit.study` | review_regression, study |
| `conjkit.tiles.exact` | review_regression, scale.exact |
| `conjkit.tiles.shards` | review_regression, scale.shards |
| `conjkit.trace` | — |
| `conjkit.trajectory` | — |
| `conjkit.trajectory_consumers` | — |
| `conjkit.transition` | review_regression |
| `conjkit.uncertainty` | — |
| `fuzz.replay.cdm_kvn` | fuzz |
| `fuzz.replay.cdm_xml` | fuzz |
| `fuzz.replay.csv` | fuzz |
| `fuzz.replay.epoch` | fuzz |
| `fuzz.replay.ocm_kvn` | fuzz |
| `fuzz.replay.oem_kvn` | fuzz |
| `fuzz.replay.oem_xml` | fuzz |
| `study.adapters` | registry.coverage, review_regression, study |
| `study.fleet_minima` | review_regression, study |
| `study.fleet_search` | study |
| `study.native` | study |
| `study.pair_geometry` | study |
| `study.pair_screen` | review_regression, study |
| `study.policy` | review_regression, study |
| `study.reasons` | study |
| `trajectory.native_client` | — |

## Process tests

These run the command-line executable.

| Test | Labels |
| --- | --- |
| `cli.advanced_pc` | cli, review_regression |
| `cli.baseline` | cli, review_regression |
| `cli.fleet` | cli, review_regression |
| `cli.geometry` | cli, review_regression |
| `cli.messages` | cli, review_regression |
| `cli.ocm` | cli, review_regression |
| `cli.operator` | cli, review_regression |
| `cli.path_sampling` | cli, review_regression |
| `cli.remedy` | cli, review_regression |
| `cli.screen` | cli, review_regression |
| `cli.study` | cli, review_regression |
| `cli.test_inventory` | cli |
| `cli.tracss` | cli, review_regression |
| `cli.trajectories` | cli, review_regression |
| `cli.trajectory_mc` | cli, review_regression |

## Review case labels

Select a test by the acceptance case it reproduces with `ctest -L`.

| Case ID | Test |
| --- | --- |
| `f4.grid` | `conjkit.grid` |
| `f5.link` | `conjkit.replay_linkage` |
| `f5.units` | `conjkit.io.units` |
| `f9.edges` | `conjkit.plane_edges` |
| `fuzz` | `fuzz.replay.cdm_kvn` |
| `fuzz` | `fuzz.replay.cdm_xml` |
| `fuzz` | `fuzz.replay.csv` |
| `fuzz` | `fuzz.replay.epoch` |
| `fuzz` | `fuzz.replay.ocm_kvn` |
| `fuzz` | `fuzz.replay.oem_kvn` |
| `fuzz` | `fuzz.replay.oem_xml` |
| `registry.coverage` | `study.adapters` |
| `scale.exact` | `conjkit.tiles.exact` |
| `scale.preparation` | `conjkit.preparation_scaling` |
| `scale.shards` | `conjkit.tiles.shards` |
