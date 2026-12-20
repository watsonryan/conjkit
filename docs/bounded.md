<!--
@file bounded.md
@brief Bound reporting work and compare serialized traces with independent captures.
@author Watson
-->

# Bounded reporting replay

[`reporting::cycle`](../assessment/include/conjkit/reporting/bounded.hpp) evaluates
up to 64 jobs per call and leaves unfinished jobs for the next call.
It accepts checked events for all four [v1.7 service and source
combinations](reporting.md#reporting-profile). The restricted build of
`conjkit::reporting` has no device drivers, data loaders, dynamic
containers or orbital calculations.

## Calling a cycle

1. Assign a new nonzero snapshot ID for every change to the jobs or their
   order. Keep the jobs immutable and separate from the output buffer.
   Start with `Slice{snapshot, 0}`.
2. Supply space for published rows, a limit of 1 to 64 jobs and a bounded
   monotonic tick reader. The absolute tick deadline is exclusive.
3. Call `reporting::cycle`. Consume only the first `used` rows. Check
   `stop`, `faults` and `review`. Accumulate review requirements across
   calls. Resume from `next` with that same snapshot.
4. Retain any pending suffix. A budget, capacity, deadline, clock, snapshot
   or cursor error leaves work outstanding. A recorded delivery, cancellation,
   unknown comparison, local match or typed fault requires review.

The loop checks the clock before computing each row and again before
publishing it. If the second check fails or reaches the deadline,
the row stays pending. Budget time for clock reads, publication,
interrupt service, handoff and scheduling. Ticks may not wrap
within a cycle. A blocked reader and a permanently stalled clock require
independent protection.

## Verification

```sh
cmake -S . -B build/restricted -DCONJKIT_FLIGHT=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/restricted --parallel
ctest --test-dir build/restricted --output-on-failure
build/restricted/test_bounded > build/captured.txt
cmake -DCAPTURE="$PWD/build/captured.txt" -P cmake/check_trace.cmake
```

The [fixture](../tests/reporting/test_bounded.cpp) writes 70 canonical
hexadecimal records. An independent runner may supply the same output
from a target. The comparison accepts LF or CRLF and an optional final
success summary. A missing row, altered byte, changed order or failure
diagnostic breaks the pinned digest.

`wire` produces 48 bytes. Big-endian 64-bit values store index, primary,
secondary and message, followed by the 32-bit revision. The next byte
packs CDM receipt, CAN receipt, cancellation and review into bits 0 to 3.
The status byte is zero on success or one plus the fault value. Three
profile bytes encode requested revision, service and source. The last
seven bytes hold time status and two triples of match, failure mask and
unresolved mask, all zeroed on error. This trace omits raw inputs and
timing. Preserve both separately.

With tests enabled, the restricted build checks undefined references,
the linked archive list and compiler stack reports. Set
`-DCONJKIT_FRAME_LIMIT=512` for an illustrative limit on each compiled
reporting function. The limit excludes callees, hardware context and
interrupt nesting. The original development-host measurements put the
largest Release frames at 240 bytes with Apple Clang and 352 bytes with GCC 16.
The checks rejected a 1-byte limit and a truncated capture. Qualification
requires a target call graph, memory bounds, worst-case execution times,
floating-point checks, fault injection and measured hardware equivalence.
