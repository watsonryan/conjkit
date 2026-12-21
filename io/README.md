<!--
@file README.md
@brief Host product reader contracts, validation and verification results.
@author Watson
-->

# Host product readers

Use `conjkit::io` to decode a CDM or OEM into SI units while preserving
the original message. Pass the complete message in binary mode to keep
line endings intact. Choose the [strict](#original-strict-subset) or
[extended provider](#extended-provider-grammars) grammar explicitly.

Include `<conjkit/io/products.hpp>` and link `conjkit::io`. This C++23
static library depends only on `conjkit::types` and uses host allocations
and exceptions internally. Flight builds omit it.

```cpp
auto result = conjkit::io::parse_cdm_kvn(bytes);
if (result) {
    event.miss = result->miss;
    event.pc = result->pc;
}
```

For trajectories, link `conjkit::trajectory_readers` and include
`<conjkit/io/readers.hpp>`. `parse_ocm_kvn` decodes an [OCM](../docs/ocm.md).
`parse_csv_trajectory` and `parse_csv_covariance` read the
[CSV columns](../docs/pair_screen.md) accepted by the command-line tool.
Each takes the caller's `OffsetTable` and returns SI values with TAI epochs.
`parse_epoch` and `utc_label` convert single timestamps exactly.

Here `event` is a caller-owned `conjkit::ProviderEvent`. A successful read owns
`raw` and every decoded value. Replay the received message by writing `raw`
verbatim. Editing a field leaves those bytes untouched. On failure, inspect
`result.error().line` and `reason`. Keep rejected input in the caller's archive.
Readers are stateless. Each update yields a separate observation. The caller
assigns archive IDs, source, revision, receipt time, eligibility and cancellation.

## Decimal unit conversion

The product decoder revision is `conjkit.io.si-decimal.v2`. It shifts the decimal
exponent by 3 for kilometers or 6 for squared kilometers before rounding once to
binary64. This includes mixed position and velocity covariance, Cartesian rates,
acceleration and all supported KVN and XML products. The original tokens, units
and line endings remain in `raw`. Hash the raw bytes separately from the decoder
revision and the normalized model. Nonzero values that round to zero and values
that overflow are rejected. A representable nonzero subnormal is accepted.

For example, `7000.000002 [km]` and `7000000.002 [m]` both produce
`0x1.ab3f00020c49cp+22` meters. Exact shared-state replay still requires the same
identifier, frame, time knot and state. Ground replay can instead declare
`ground::Policy::association` for independent estimates at the same knot. Both
Euclidean residuals must meet their respective inclusive limits in m and m/s.
The policy is bound to the evidence. It does not relax revision checks.

### Pinned decoder comparison

In the [archived SI decoder comparison](../docs/verification/141560e.md#r05--si-decoding-and-identity)
against `141560e`,
seven of 636 Cartesian fields changed by one binary64 step across
53 CDMs. Those changes affected 19 selected values. All 159 calls
retained their adoption codes, review status, reason flags and decisions
at the four study thresholds.

The table gives SI bit patterns and the affected calculation stages
for automatic shared density, automatic independent errors and a forced
three-stage independent comparison. To isolate the decoder change,
the study reran the frozen binary with SI decimals prepared independently
from the original source. That control reproduced every revised trace.

| Row | Object and field | 141560e | Revised | Shared | Independent | Forced |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 1 X | `c136d6e553c85af0` | `c136d6e553c85aef` | plane | plane | plane, reduced, integrated |
| 23 | 2 X_DOT | `c082d2b7b8e5252a` | `c082d2b7b8e52529` | none | none | reduced, integrated |
| 34 | 2 Y_DOT | `c091b503c044715e` | `c091b503c044715d` | plane, reduced | plane, reduced | plane, reduced, integrated |
| 36 | 2 Y_DOT | `40b23852ad400c9e` | `40b23852ad400c9d` | plane, reduced | plane, reduced | plane, reduced, integrated |
| 44 | 2 Z | `411423d24c84b7e8` | `411423d24c84b7e7` | plane, reduced | plane, reduced | plane, reduced, integrated |
| 46 | 2 X | `415907901afea376` | `415907901afea377` | plane, reduced | plane, reduced | plane, reduced, integrated |
| 50 | 2 Y | `c147e4384385fad2` | `c147e4384385fad3` | plane, reduced | plane, reduced | plane, reduced, integrated |

To repeat the [comparison](tests/decoder_diff.py), use the frozen
`141560e` driver in `BASE_HOST`, the decoder revision's driver in `HOST`
and the original handoff and CDM directory. Substituting a newer driver
also tests later changes to covariance handling and method selection.
The last argument must be a fresh directory.

```sh
python3 -B io/tests/decoder_diff.py "$BASE_HOST/conjkit_orbital" \
  "$HOST/conjkit_orbital" "$HANDOFF" "$CARA/DataFiles/PcTestCaseCDMs" "$OUT"
```

The command verifies the pinned input roster and workbook.
`fields.jsonl` gives every changed component, its source token and normalized
bits. Join on worksheet row to `methods.jsonl` for all projections, stages,
diagnostics and cuts, including unchanged calls. `roster.jsonl` contains
input hashes and transformed covariance and sensitivity changes.
`summary.json` records driver hashes and unexpected differences.

## Original strict subset

The [test fixtures](tests/products.cpp) show the exact field order and spellings.
Unknown, repeated, reordered and empty assignments fail. KVN accepts printable
ASCII, tabs, LF or CRLF, blank rows and whole-line COMMENT records. Values
cannot contain another equals sign. All timestamps use UTC calendar dates in
1972–2261, uppercase T, hours through seconds, optional 1–9 fractional digits
and optional Z. Invalid dates, leap-second labels, time-zone offsets and ordinal
dates fail. Supply the independently resolved TAI minus UTC offset in whole
seconds at each label to `Utc::to_tai`. The accepted offset range is 10–99 s.
The arithmetic check alone cannot verify historical correctness.

Supported frame labels are GCRF, EME2000, ITRF, ITRF2000, ITRF2008, ITRF2014
and ITRF2020. States retain their source frame. Consumers must resolve frame
realizations and transform states and covariances before comparing them.

### CDM 1.0

`parse_cdm_kvn` reads creation date, originator, optional MESSAGE_FOR, message ID,
TCA and miss distance. Optional relative speed, position and velocity follow.
Each supplied RTN vector requires all three components. Pc and its method label
are independently optional. Missing Pc stays absent, zero stays present, and
malformed or out-of-range Pc fails the entire read.

Miss and Pc preserve the numeric token and use exact decimal evidence. The
unsigned magnitude must fit a signed 64-bit coefficient including trailing zeros.
Explicit exponents range from −999 to 999. Numeric tokens are limited to 128
bytes. Distances use [m] or [km] and velocities use [m/s] or [km/s] after
whitespace. Pc is dimensionless. Nonfinite values and conversion overflow in
binary64 state or covariance components fail.

OBJECT1 and OBJECT2 require distinct catalog/designator pairs, object name,
international designator, ephemeris name, covariance method, maneuverability,
frame and six state components. OBJECT_TYPE and ORBIT_CENTER are optional.
Only Earth is supported. Descriptive labels remain opaque provider text.

Each optional RTN covariance requires all 21 lower-triangle entries in row order.
Units are `m**2`, `m**2/s` and `m**2/s**2` or the respective kilometer forms, enclosed
in brackets. The reader converts to SI. A zero velocity variance is accepted
only if its full row and column are zero. All remaining Cholesky pivots must
be finite and positive. This numerical check provides no conditioning
guarantee. No provider uncertainty scale, confidence level, hard-body radius or
rounding convention is inferred. Missing scale remains unknown. The reader
does no covariance repair, method selection, physical consistency check or Pc
calculation.

### OEM 2.0

`parse_oem_kvn` reads creation date, originator and one or more Earth-centered
UTC segments for one object name and ID. META_START and META_STOP enclose
identity, center, frame, time system and inclusive start and stop. Each sample
contains an epoch followed by three positions in km and three velocities in
km/s. Output uses SI. Samples must increase strictly and cover both endpoints.
Segments cannot overlap or share an endpoint. Gaps remain explicit. There is
no interpolation across or within segments. Acceleration, interpolation
directives, usable windows and OEM covariance blocks are unsupported.

### XML

`parse_cdm_xml` and `parse_oem_xml` recognize a fixed XML grammar with the same
field checks. Use the exact unqualified root, id and version attributes,
container names, double quotes and attribute spacing shown in the fixtures.
The UTF-8 declaration shown there is optional. Dimensional leaves require
`units`. OEM state vectors require km and km/s. Text is single-line ASCII
without surrounding whitespace. Namespaces, extra attributes, entities, DTDs,
comments, CDATA and self-closing elements fail. This subset has no schema
validation or general XML dependency.

## Extended provider grammars

Use `parse_provider_cdm_kvn`, `parse_provider_cdm_xml`,
`parse_provider_oem_kvn` or `parse_provider_oem_xml` for additional fields.
These entry points preserve the complete original document in `raw`. They
accept calendar and ordinal dates such as `2024-060T00:00:00Z`. The strict
entry points retain their original field grammar. Neither grammar retries a
malformed record under a different interpretation.

### Provider CDMs

The extended CDM 1.0 reader supports the following additions.

- A screening period with ordered start and stop, optional RTN or TVN box
  or ellipsoid dimensions in m or km, and optional entry and exit times.
  The original dimension convention stays with the provider. No eligibility
  decision follows from these values.
- Ordered operator contact, force model, observation-span and count fields,
  residuals, weighted RMS, areas, mass, fitted ratios, thrust acceleration
  and SEDR. The [reader](src/products.cpp) lists accepted keys and units.
  `extensions` retains their text. Negative CD_AREA_OVER_MASS and SEDR
  estimates set `negative_estimate` for review. The reader performs no
  force calculation. It rejects invalid units and counts used above available.
- RTN covariance units with either `**` or `^` exponents. A km² numerator
  multiplies the value by 10⁶, including cross and rate rows. The same
  requirements for completeness and positive pivots apply.
- CARA COMMENT assignments for SCREENING_OPTION and HBR before OBJECT1.
  Each object can supply COVARIANCE_SCALE_FACTOR, EXCLUSION_VOLUME_RADIUS,
  OD_DATA_SOURCE and a complete DCP group. Density uncertainty is
  dimensionless. RTN sensitivity vectors use m and m/s or m/sec. Other
  comments remain in raw bytes. Repeated or misplaced recognized fields
  and incomplete sensitivity triples fail. KVN object assignments follow
  their OBJECT line. In XML, the enclosing segment determines ownership.
  An assignment in the second metadata section belongs to OBJECT2 even
  when its COMMENT precedes the OBJECT element. Message assignments must
  appear outside the object segments.

HBR, object exclusion radii and covariance scale are independent evidence.
Missing values remain absent. No scale, radius combination, density correction
or cross-correlation is inferred or applied. Do not silently substitute one
of these quantities for another.

To use a documented scale in `analysis::estimate`, set the object's
`analysis::Model::scaling` entry to `Scale::provider_covariance` for a
covariance factor or `Scale::provider_sigma` for a standard deviation
factor. The latter is squared once. Either provider mode requires a
present positive token and a caller multiplier of one. The default
`Scale::supplied_covariance` uses only the caller's multiplier. Each
`Estimates::scaling` entry records the convention, input and actual
covariance multiplier. Supply any cross covariance already scaled.
The multistep calculation applies neither provider scaling nor density
correction implicitly.

### Provider OEMs

OEM 2.0 can include USEABLE_START_TIME and USEABLE_STOP_TIME inside the
segment, LINEAR, LAGRANGE or HERMITE interpolation metadata and a positive
degree. LINEAR requires degree one if supplied. The reader preserves these
instructions without interpolating or trimming samples. Three acceleration
columns in km/s² are optional as a group and must be consistent within a
segment. Returned accelerations are in m/s².

Both OEM readers require strictly increasing state epochs throughout the
file. Each segment must start after the preceding segment ends, including
any interpolation padding. Gaps remain explicit. See the supported
[interpolation profiles](../docs/ephemeris.md#interpolation-model) before
using provider data for screening.

After the states, a KVN COVARIANCE_START block holds one or more EPOCH
records with optional COV_REF_FRAME and six lower triangle rows of lengths
one through six. Matrix units are implicit km², km²/s and km²/s². Each
epoch must fall within the segment and strictly follow the previous one.
Each matrix carries its own Cartesian frame, defaulting to the segment
frame. The same zero velocity variance rule applies as for CDMs.
A covariance epoch need not coincide with a state sample. No
interpolation, epoch alignment or automatic frame substitution takes place.

### Restricted XML

Provider mode accepts the optional XML 1.0 declaration with or without
UTF-8 encoding, reordered double-quoted root id and version, and optional
`xmlns:xsi` and `xsi:noNamespaceSchemaLocation` hints. Hints are inert.
No URL, schema, entity or external file is opened. Named COMMENT elements
can supply the CDM assignments above. CDM data accepts odParameters and
additionalParameters containers. OEM acceleration and covariance elements
require explicit kilometer-based units. Input still uses the fixed ASCII
grammar and container order in [xml.cpp](src/xml.cpp). Arbitrary namespaces,
XML comments, entity references including predefined entities, processing
instructions, DTDs and unrecognized fields fail. XML support has synthetic
coverage and has not been validated against a general CCSDS schema.

## UTC and Cartesian preparation

Include `<conjkit/io/transport.hpp>` for these additional host operations.

```cpp
auto epoch = conjkit::io::resolve(cdm.tca, offsets, claimed_offset);
if (epoch) {
    auto source = conjkit::io::inertial_cartesian(cdm.objects[0], *epoch);
    if (source) {
        auto target = conjkit::io::transport(*source, rotation, offsets);
        // Inspect target or target.error() before using the result.
    }
}
```

### Time coverage

Supply an immutable `OffsetTable` whose backing span outlives each call.
The first entry is the baseline on its inclusive effective date. Subsequent
entries must be strictly increasing first-of-month steps of exactly +1 or
−1 s. The end date is exclusive. Pin a table covering every relevant date
and its leap transitions. The table cannot establish its own historical
authenticity or detect an omitted change. No default leap database is used.

`resolve` validates the table, checks an optional independently claimed offset
and uses the actual UTC day length. `parse_utc_label` additionally handles
23:59:60 on a positive leap day, including fractional nanoseconds. The
deleted final second on a negative leap day is invalid. Use `resolve` on
these labels. Calendar and ordinal product readers without a table still
reject explicit second 60. Ordinary product labels require table resolution
before use in a time-sensitive calculation.

### Frame and covariance conventions

`inertial_cartesian` accepts GCRF or EME2000 state vectors and assumes the
CDM velocity errors are instantaneous projections of inertial velocity
errors. It constructs the radial unit vector, normal from position cross
velocity, and transverse from normal cross radial. It rotates both covariance
blocks and the cross terms with that same basis. It rejects zero vectors and
a position-velocity angle with absolute sine at most 10⁻⁸. A rotating-frame
coordinate derivative would require its own basis derivative. An ITRF
state cannot be used to infer the inertial RTN basis directly.

`inertial_cartesian` rejects singular covariance by default. When a
velocity component is explicitly deterministic, pass
`allow_deterministic = true` to accept its zero row and column. Rotation
preserves the rank deficiency even if all rotated variances are positive.
The [multistep selector](../docs/multistep.md) enables this option and
checks the original RTN velocity terms before attempting orbital methods.

`transport` accepts a Cartesian state and optional Cartesian covariance at
the exact rotation epoch. R maps source column vectors to target axes. D is
its derivative per SI second. Position, velocity and covariance follow

```text
r' = R r
v' = D r + R v
J  = [ R  0 ]
     [ D  R ]
P' = J P Jᵀ
```

Only rotations about a shared origin are supported. Distinct realized
frames are required. A bare ITRF label must be resolved by the caller.
`transport` checks proper handedness, row orthogonality within 10⁻¹² and
the derivative of orthogonality within 10⁻¹³ per second. Source and target
covariances must be finite and exactly symmetric with positive diagonal.
Cholesky pivots of the correlation matrix must exceed 10⁻¹². This is a
conditioning guard, with no global error bound or matrix repair.

Terrestrial transforms require EarthOrientation evidence at the same epoch
with a table-verified offset. Absolute input limits are 1 s for UT1 minus
UTC, 10⁻⁴ rad per pole component and 0.1 s for excess length of day. For
inertial to terrestrial conversions in either direction, the spin magnitude
and signed terrestrial Z component must match the length-of-day-adjusted
nominal rate within 10⁻⁹ rad/s. These are consistency checks. The caller
must supply traceable EOP data and evaluated R and D. The library does not
compute precession, nutation, Earth rotation phase, polar motion or their
derivatives from raw EOP. It cannot verify that UT1 or pole coordinates
were used correctly to generate the supplied rotation. There is no
translation, realization scale, acceleration or EOP uncertainty transport.

## Verification

Run the reader, [decimal unit](tests/units.cpp) and transport tests
from the repository root. Omit
`CONJKIT_CDM_CORPUS` and the `test_io_corpus` target to use only
synthetic inputs.

```sh
cmake -S . -B build/io-check -DCMAKE_BUILD_TYPE=Release -DCONJKIT_UBSAN=ON \
  -DCONJKIT_CDM_CORPUS=/path/to/PcTestCaseCDMs
cmake --build build/io-check --parallel 2 \
  --target test_io test_io_units test_io_transport test_io_corpus
ctest --test-dir build/io-check -R '^(conjkit[.]io|f5[.]units$)' --output-on-failure
```

[Reader](tests/products.cpp) and [transport](tests/transport.cpp) tests
cover exact Pc boundaries, malformed KVN and XML, raw replay, mixed units,
signed leap days, invalid offsets, a hand-computed rotating quarter-turn
and inverse, Earth spin, RTN projection, cross terms and covariance
conditioning.

The recorded [external CARA run](tests/corpus.cpp) decoded 53 distinct
CDMs, preserved the input bytes and prepared all 106 inertial objects
with complete 6×6 covariance matrices. The reader flagged two negative
estimates. The corpus test uses a fixed 37 s offset for 2020–2024.
The repository omits the reference messages.

This run checked ingestion and numerical preparation. Reproducing provider
Pc, independently validating every field, certifying an Earth model or
assessing other providers and revisions requires separate evidence.
