<!--
@file bfmc.md
@brief Portable external brute-force Monte Carlo trial interchange and validation.
@author Watson
-->

# External Monte Carlo trials

Use [`bfmc::read`](../probability/include/conjkit/bfmc.hpp) to check external
`CONJKIT-BFMC/1` trial records against an independent archive entry.
The reader counts a hit when a trial's minimum center separation is at
most the combined radius. It compares the reported integer micrometer
values. The producer must establish that each minimum covers the full
closed window.

Include `<conjkit/bfmc.hpp>` and link `conjkit::bfmc`. It brings in
`conjkit::sequence`, digest, sampling and rates. Read the original bytes
in binary mode and pass them to the reader. Retain the bytes and manifest
in an immutable archive.

## Contract

Each product covers one ordered object pair, one local minimum, one
fixed simulation window and one predeclared sample size. Each trial
contributes one Bernoulli observation even if the pair enters repeatedly.
The producer asserts independent, identically distributed trials with
equal weight and a fixed combined spherical radius. Stopping based on
observed outcomes violates this model.

A synthetic complete document follows. Its manifest digest is SHA-256 of
the ASCII bytes `synthetic study v1` without a newline. The example has two
hits among three trials. It illustrates serialization only.

```text
CONJKIT-BFMC/1
primary=12
secondary=34
event=56
manifest_sha256=87afa323109cac546759cd256e7dff2d9ecdcc05003311fa0ac5f16d4f54913e
created_tai_ns=70
start_tai_ns=-100
tca_tai_ns=0
stop_tai_ns=200
radius_um=1000000
trials=3
model=iid-fixed-sphere
index,duration_ns,closest_tai_ns,minimum_um,hit
0,300,-100,1000001,0
1,300,0,1000000,1
2,300,200,0,1
```

Use exactly the shown ASCII header order, key spelling, model, column names,
commas and LF line endings. Every line including the last ends in LF.
Lines contain 1–128 bytes before LF. Extra rows, comments, whitespace, BOM,
CRLF, NUL, quoting, alternate units and unknown fields fail. Integers use
canonical base ten. Zero is `0`. Leading zeros, plus signs, negative zero,
scientific notation and fractional values fail.

| Field | Meaning and required range |
| --- | --- |
| primary, secondary | Distinct nonzero unsigned 64-bit object keys in protected-first order |
| event | Nonzero unsigned 64-bit archive key specific to this minimum |
| manifest_sha256 | Exactly 64 lowercase hexadecimal digits matching the pinned manifest |
| created_tai_ns | Producer creation time at or before archive receipt |
| start_tai_ns, tca_tai_ns, stop_tai_ns | Strictly positive window duration with nominal TCA inside, endpoints included |
| radius_um | Positive unsigned 64-bit combined radius in micrometers |
| trials | Fixed count from 1 through `sampling::max_trials`, also bounded by the caller |
| index | Unsigned trial ordinal, consecutive from zero through trials minus one |
| duration_ns | Unsigned 64-bit elapsed nanoseconds equal to stop minus start |
| closest_tai_ns | Trial minimum epoch inside the shared closed window |
| minimum_um | Unsigned 64-bit center separation in micrometers |
| hit | Exactly `1` when minimum_um ≤ radius_um and `0` otherwise |

All absolute times are signed 64-bit nanoseconds from 1970-01-01 00:00:00
TAI. The duration comparison supports the full unsigned difference of two
signed endpoints. A forecast window may extend beyond the receipt cutoff.
The integer micrometer comparison is exact for the supplied values. A
conversion that could change a boundary outcome requires the producer to
resolve that uncertainty before export.

## Archive binding and adoption

Populate `bfmc::Request` from an independent archive record. Require a
known receipt and inclusive cutoff, both in TAI. Supply the expected
`Scope`, SHA-256 of the complete product including its final LF, explicit
byte and trial ceilings, and a positive normal binary64 marginal confidence
below one. Both hashes must be nonzero. Pin the manifest before running
the study and the resulting product at archive intake. Computing the
expected product hash from an untrusted input during replay defeats the
integrity comparison.

The manifest should bind the provider and software build, snapshot and
minimum identity, input hashes, state and covariance conventions, dynamics,
frames, time conversion, closest-approach search accuracy, random stream,
sampling design, fixed count, quantization and radius. The format treats
manifest bytes as opaque. SHA-256 equality detects mismatched bytes under
trusted pins. It cannot authenticate a producer, certify the manifest or
prove statistical independence, duration coverage or global minimality.

```cpp
#include <conjkit/bfmc.hpp>

auto load_trials(std::string_view bytes, const conjkit::bfmc::Request& request,
                 conjkit::sequence::Engines& engines) {
    auto product = conjkit::bfmc::read(bytes, request);
    if (product) engines.sample = [sample = product->sample] { return sample; };
    return product;
}
```

Use fresh `engines` for each study. Check the result before running the
selector and keep the entire product for provenance. Its owned scope
includes the manifest hash, and
`sample.external` contains the verified product digest. Later mutations
to the caller's input buffer or request do not affect the result. The
sequence plan controls whether sampling is attempted. Declare the relative
precision requirement in `plan.sample_relative_target` before the study.
Check the trace for adoption as `sequence::Code::external`, confidence
limits and any limit failure. A missing requirement, zero hits or a
central interval too wide to meet the requirement keeps review open.
Zero hits still give a positive one-sided upper limit when the calculation
succeeds. The reader uses only the reported minima. It neither reruns the
trajectories nor combines studies.

The reader rejects future receipts before inspecting bytes. It checks
request and resource limits before hashing, then checks the digest before
parsing. The SHA-256 byte count must be below 2⁶¹. Work is linear in the
supplied bytes with fixed auxiliary storage. A failure reports its category
and one-based line, or line zero for pre-parse failures. No partial sample
is returned. Keep rejected evidence for separate review.

## Verification and limits

The [reader tests](../tests/bfmc.cpp) use synthetic products. No verified
NASA raw BFMC layout or external reference product is bundled. The reader
supports only the text format above. Native binary dumps, MAT files,
weighted trials, adaptive studies, aggregated counts, shard merging and
alternate geometries fall outside this contract.

Run the reader tests from the repository root.

```sh
cmake --preset release
cmake --build --preset release --target test_bfmc
ctest --preset release -R '^conjkit\.bfmc$'
```

The checks cover individual metadata and trial mutations with repinned
digests, raw corruption against the original pin, all truncated prefixes,
closed boundaries, integer extremes, resource ceilings, receipt isolation
and retention of zero-hit evidence without adopting a probability of zero.
