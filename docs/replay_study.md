<!--
@file replay_study.md
@brief Reproduce a deterministic synthetic replay, omission detection and successful retry.
@author Watson
-->

# Replaying a fleet study

The [C++ example](../examples/replay_study.cpp) removes a contact from
a worker reply and recomputes its checksum. Independent labels expose
the omission. Exhaustive replay identifies the affected range for retry.

The default CTest case uses 32 objects. `--stress` uses 4,096. Both link
the installed `conjkit::manifest`, `conjkit::shards` and `conjkit::audit`
libraries. Run from the repository root with a single-configuration
CMake generator.

```sh
cmake -S . -B build/study -DCMAKE_BUILD_TYPE=Release
cmake --build build/study --parallel
cmake --install build/study --prefix "$PWD/build/study/prefix"
cmake -S tests/consumer -B build/study/consumer -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$PWD/build/study/prefix"
cmake --build build/study/consumer --target replay_study
build/study/consumer/replay_study
build/study/consumer/replay_study --stress
```

## Known contacts

The four-second slab contains groups of two objects. Group g starts at
(100g, 0, 0) and (100g − 8, 0.5, 0) meters. Only the second member moves,
at 4 m/s along X. Each group's squared range is (4t − 8)² + 0.25 m²
with t in seconds. Its minimum is at exactly two seconds. Adjacent groups
remain at least 84 m apart along X. A closed one-meter screen therefore
has exactly one contact per group and no contact between groups.

## What the executable checks

1. Encode a synthetic manifest with one entry per required dependency
   family. Verify a byte-identical decode and re-encode. Hash these bytes
   and use that identity with the same receipt cutoff throughout.
2. Freeze the ordered catalog and dispatch [pair ranges](shards.md).
   Join in arrival order and reverse order. Change the shard width and
   submit jobs in reverse. Require identical complete result digests.
3. Remove one hit, adjust the counters and recompute the worker checksum.
   The modified packet is internally consistent. The independent label
   comparison must detect exactly one missing event. Exhaustive replay
   must reject the entire affected range.
4. Retry that ordinal from the frozen inputs and repeat exhaustive
   verification. Require the original result digest. Compare retained
   role-sensitive pair identities and outward closest-approach windows
   against the exact labels with zero gap tolerance. Each rounded endpoint
   must be within one nanosecond of the label. This allows outward conversion
   of a floating-point time to integer nanoseconds. Require full matches
   and no extras.

The process exits with status 1 on any failed invariant or 2 for an
invalid command line. No files, network access or threads are needed at
runtime. The timing fields vary by machine and load.

## Observed synthetic workload

| Counter after retry | Default | Stress |
| --- | ---: | ---: |
| Tracks | 32 | 4,096 |
| Required unordered pair-slabs | 496 | 8,386,560 |
| Pruned by the worker index | 480 | 8,384,512 |
| Tested by the worker kernel | 16 | 2,048 |
| Retained hits and matched labels | 16 | 2,048 |
| Missing, extra, unresolved, gaps, faults | 0 | 0 |
| Pair timelines retried after the injected omission | 37 | 131,072 |

Five consecutive stress runs on arm64 macOS using Apple Clang 17.0,
C++23, `-O3 -ffp-contract=off -fno-fast-math` gave these local elapsed
times in milliseconds. The example and its source dependencies were
compiled directly with these options for this measurement.

| Phase | Median ms | Largest observed ms |
| --- | ---: | ---: |
| Forward, 64 sequential jobs of up to 131,072 pairs | 83.332 | 96.718 |
| Reverse, 112 sequential jobs of up to 75,001 pairs | 86.645 | 96.595 |
| Exhaustive join after retry | 773.141 | 835.229 |
| Whole study including two exhaustive joins | 1,764.008 | 1,910.613 |

The slowest single job in these runs took 2.590 ms. The five final
stress digests were identical.

```text
de39cf8c8cd26ca2dab75051fdd986cf7597dd79ceb48adacba2778ff36fe67a
```

In the stress run, workers sent one pair in 4,095 to the linear kernel.
The [101-run benchmark](performance.md) measures this same sparse geometry
with the installed package. Exhaustive replay and the
index share the geometry kernel. Analytic labels independently test
these specific contacts. The manifest hashes scenario descriptors,
including a synthetic executable recipe. Real replay requires the
actual artifacts and build environment, their verified provenance,
a trusted information cutoff and a labeled operational history.
These observed timings provide no upper latency bound for another
catalog, dense overlap, distributed execution or flight hardware.
