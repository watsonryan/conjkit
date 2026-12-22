<!--
@file architecture.md
@brief Choose C++ targets, checked inputs and result types.
@author Watson
-->

# C++ architecture

## Choose the smallest target for the job

Use `find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS geometry)` and
link `conjkit::geometry` to screen linear tracks or normalized trajectories.
This path needs no message reader, probability method or assessment policy.

| Target | Responsibility | Main dependencies |
| --- | --- | --- |
| `geometry` | Track screening, normalized ledgers and verified partitions | trajectory, digest |
| `decoders` | CSV, OEM, OCM and CDM, including UTC conversion | trajectory |
| `provenance` | Run manifests and revision dependencies | digest |
| `screening` | Geometry with OEM inputs, time tiles and replacement scenarios | geometry, decoders, provenance |
| `probability` | Encounter, trajectory or sampling distribution | encounter, trajectory, digest |
| `io` | Product readers and their adapters to numerical methods | decoders, probability |
| `assessment` | Evidence, history and policy | reporting, probability, provenance |
| `study` | Ground workflows and cross-domain results | screening, io, assessment and numerical libraries |

The restricted flight profile continues to install only types, reporting
and their combined core interface. Use a separate installation prefix for each profile.

### Updating an existing C++ application

Recompile the application and its dependencies together. Public object layouts changed.
Use the exported CMake targets so the link order follows the package.
An application that calls policy or probability methods alongside the screen
must now link those domains explicitly. See [the catalog example](../examples/catalog_screening/CMakeLists.txt).

For one pair, [the checked factories](pair_screen.md) in
`<conjkit/pair_analysis.hpp>` validate the radii and selection before execution.
The original `pair_screen::evaluate` remains available.
For parallel all-pairs work, replace direct construction of
`fleet_minima::Search` with `Search::make(request, roster, slices, tile)`.
Check the returned `std::expected` before issuing queries. Keep the input buffers
alive and unchanged until every query finishes. Supply the same explicit group
only for files known to represent the same object. Per-source radii override
the primary and secondary defaults in roster order. The screen must enclose
their sum for each eligible pair, including each applicable box half width.
See the [fleet tests](../tests/fleet_search.cpp) for a complete example.

## Choose a study header

The umbrella `<conjkit/study.hpp>` remains available. Each header below can
also be included directly under `<conjkit/study/…>`.

| Header | Use |
| --- | --- |
| `errors.hpp` | Handle preparation issues and execution status |
| `campaign.hpp` | Bind products to archive identities and construct scenario overlays |
| `specification.hpp` | Select inputs, methods, settings and work limits |
| `preparation.hpp` | Freeze a specification and inspect planned duties |
| `measurement.hpp` | Distinguish a probability, upper bound, trial fraction and expected entry count |
| `results.hpp` | Read visit support, coverage and native rows |
| `execution.hpp` | Collect results or stream them through a transaction |
| `comparison.hpp` | Assess evidence or check a numerical reference |

## What reconciliation guarantees

Obtain a `RunSummary` from `study::execute` and keep the original
`PreparedStudy` or a copy to call `RunSummary::reconciles`.
A fresh call to `prepare` creates a distinct identity even with identical data.
The stored weak references allow input storage to be released while the result
remains readable. Reconciliation checks required and optional attempts, row order,
method settings, native result types, scalar values and counts in memory.
The check does not recompute the geometry, validate every diagnostic field
or authenticate a serialized archive. Use the saved-run checks in the
[study guide](study.md) for persisted records.

## Performance and verification

Build the [screening benchmark](fleet_index.md#verification-and-benchmark)
to time sparse and dense catalogs separately. Each case runs once to warm up
and five more times for the CSV rows. Timings separate the direct index,
snapshot construction, sixteen serial worker tasks and exhaustive verification.
The example checks the analytical hit count in every run. An error returns a
nonzero status. Compare medians on the same host and compiler with other builds idle.
See the [before and after measurements](performance.md#screening-and-verification).

The coordinator uses the immutable validated snapshot to replay every pair
and slab. It shares the linear classifier with the public paged traversal and
does not use worker pruning decisions. This checks worker completeness. It
cannot independently establish the scientific accuracy of the linear model.
