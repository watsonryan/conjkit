<!--
@file pair_screen.md
@brief Screen supplied trajectories and interpret contact, covariance and local probability.
@author Watson
-->
# Screen trajectories

[Build the CLI](../README.md#build-and-run). Run from the repository root.
The example tracks use different sampling times. Neither has a state at the
5 s closest approach.

```sh
cli=build/presets/cli/conjkit
"$cli" screen examples/screen/A.csv examples/screen/B.csv \
  --screen-radius-m 100 --primary-radius-m 2 --secondary-radius-m 3 \
  --primary-covariance examples/screen/A_cov.csv \
  --secondary-covariance examples/screen/B_cov.csv \
  --independent --pc-method foster --compute-pc required --json
```

The 100 m **screening radius** selects candidate visits by center distance.
For two spheres the **combined hard-body radius** is the sum of their
radii, here 5 m. Conjkit tests both thresholds over the common interval.
A 30 m miss enters the screen and leaves 25 m of nominal surface clearance.
Increasing the screening radius changes which visits are retained.
The Pc integration uses the combined hard-body radius. The screening radius
must be at least that large.

Use [screening windows and catalog controls](operator.md#review-a-catalog)
to limit the analysis interval, require complete coverage or rank results.
For a minimum distance without choosing a screen, use [closest](geometry_cli.md).

## Trajectories and covariance

Use one Earth-centered inertial frame and one time origin. The two trajectories
must overlap for a positive duration. Within each file, state epochs must
increase strictly across all segments, including padding. Repeated or
decreasing epochs cause exit 2 even outside the requested window.
Different objects and their covariance series can share epochs.
The default maximum gap is 60 s. Set `--max-gap-s` to the longest original
spacing you accept for these interpolants. It applies separately to each
state and covariance series, before either grid is merged.

- **OEM** accepts the [OEM 2.0 KVN and restricted XML subsets](../io/README.md#provider-oems).
  Supply UTC states in km and km/s in GCRF or EME2000. Conjkit converts
  them to SI and preserves segment gaps. The reader accepts more interpolation
  declarations than the [screening model](ephemeris.md#interpolation-model)
  can evaluate. Unsupported spans remain unclassified.
- **OCM** accepts the [OCM 3.0 KVN subset](ocm.md) with Earth-centered
  states in GCRF or EME2000. The reader checks any interpolation declaration
  against cubic Hermite and excludes padding outside the usable interval.
- **CSV** uses GCRF unless you specify `--frame EME2000`. The first column
  is `t_s` for elapsed SI seconds from a shared epoch, `tai_ns` for integer
  nanoseconds since 1970-01-01 00:00:00 TAI, or `utc` for an ISO timestamp
  such as `2025-01-01T00:00:05Z`. Use up to nine decimal places. Only
  absolute CSV times can be paired with OEM or OCM. UTC conversion uses the
  [pinned offset history](../apps/conjkit/inputs/trajectory.cpp) from January 1,
  1972 through June 27, 2027.
- **Interpolation** uses cubic Hermite for position and velocity samples,
  and straight chords for positions alone. Each state CSV needs at least two
  samples on one continuous arc. Split at discontinuities such as an impulsive
  burn. The input paths must already include any maneuvers.

Use one of these headers in a [state CSV](../examples/screen/A.csv).
Lines beginning with `#` are comments.

```text
t_s,x_m,y_m,z_m
t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps
```

For each object, choose one covariance source. Use embedded OEM or OCM
covariance, append columns after the CSV velocities, or supply a [separate
CSV](../examples/screen/A_cov.csv) on its own time grid. Match elapsed or
absolute time to the trajectory and keep epochs within its segments. An OCM
with a separate covariance file must have exactly one segment. Both inline
and separate CSVs accept either set of covariance columns.

```text
t_s,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2
t_s,c11,c21,c22,c31,c32,c33,c41,c42,c43,c44,c51,c52,c53,c54,c55,c61,c62,c63,c64,c65,c66
```

The first layout gives six distinct entries of the symmetric position
covariance in m². The second gives the lower triangle of a 6×6 Cartesian
covariance in X, Y, Z, VX, VY, VZ order. Units are m², m²/s and m²/s²
for position, cross and velocity blocks. Use covariances expressed in
the same inertial axes as the states. An unsupported covariance frame
cannot supply Pc. The screen never infers covariance from the sample spacing.
Both layouts support local Pc. A six-value row leaves velocity uncertainty
unknown. Use zeros in a 6×6 covariance only for entries assumed to be zero.
The default [ephemeris entry count](advanced_pc.md#expected-inward-entries)
requires full 6×6 covariance on both paths. The same guide describes the
additional sampling requirements for `--ephemeris-model cara` and the
assumptions for `--ephemeris-model position-only` with two 3×3 inputs.

## Choose a Pc method

Use `--pc-method` with `screen`, `catalog`, `compare-trajectories` or
[`fleet`](operator.md#screen-all-pairs). In a [pair YAML](../examples/screen/encounter.yaml),
set `assessment.pc_method`. The short names and their
[registry identifiers](../probability/methods.cpp) select the same kernels.

| Short name | Identifier | Calculation |
| --- | --- | --- |
| `disk` (default) | `conjkit.pc.disk` | [Adaptive Gaussian disk integral](pc.md) |
| `elrod` | `conjkit.pc.elrod` | [Conditional Gaussian quadrature](elrod.md) |
| `foster` | `conjkit.pc.foster.circle` | [Miss-aligned circular integral](foster.md) |
| `principal_circle` | `conjkit.pc.principal_circle` | Fixed-order principal-axis integral with adaptive fallback |

From C++, `pair_screen::find_method` resolves either spelling.
`pair_screen::method_name` and `pair_screen::method_id` return them, and
`pair_screen::registered` gives the entry in the [method registry](methods.md).

All four estimate **local 2D Pc per visit**. Use them when relative
motion is nearly rectilinear and covariance changes negligibly during
the encounter. The minimum relative speed defaults to 1 m/s
(`--min-speed-mps`). Passing this limit alone does not establish those
assumptions. The [full-window entry-rate methods](ephemeris_pc.md)
have different inputs and output semantics. Do not sum local Pc values
to estimate the probability of any collision across repeated visits.

Pc needs a unique interior closest approach, velocity samples, both
radii and valid bracketing covariances for both objects. Specify
`--independent` only if independent Gaussian errors are appropriate.
The service checks supplied covariance matrices, interpolates the inertial
position blocks linearly at the corrected local closest approach and
projects their sum into the encounter plane. Supplied velocity covariance
and cross blocks are checked but do not enter this local integral. The
command has no model for inter-object correlation.

Local methods default to `--covariance-policy cara`. Set the policy on the
command line or with `covariance_policy` in [`--config`](operator.md#reuse-settings).
After projection, [Foster](foster.md) and
[principal_circle](pc.md#fixed-order-and-covariance-policy) apply a
variance floor of `(1e-4 * combined_radius_m)²`.
[Elrod](elrod.md) leaves positive-definite planes unchanged. Use
`--covariance-policy strict` to disable clipping. The native `disk` always
uses the unmodified plane. A clipped estimate describes a changed Gaussian.
Check `covariance.remediated`, `floor_m2`, `original_variances_m2` and
`adjusted_variances_m2` on each applicable visit or method estimate.
Variances are in m², major axis first. Invalid source covariances still
prevent a probability estimate.

| `--compute-pc` | Behavior |
| --- | --- |
| `when_available` (default) | Keep geometry and record the reason for each unavailable Pc. |
| `required` | Require radii and independence. Return exit 4 if any retained visit lacks Pc. |
| `never` | Skip the probability calculation. Omit `--pc-method`. |

## Compare local Pc methods

```sh
"$cli" pc examples/screen/A.oem examples/screen/B.oem \
  --primary-radius-m 2 --secondary-radius-m 3 --independent \
  --screen-radius-m 100 --methods foster,elrod,disk
```

`pc` screens once. Eligible local methods share an unadjusted encounter
plane and combined radius. Disk and projected Monte Carlo require
positive-definite source position covariances. Under the CARA policy, Foster, Elrod
and principal circle can also project positive semidefinite inputs with
exact zero pivots and zero corresponding residuals. Selecting one of those
methods alongside disk or Monte Carlo leaves their requirements unchanged.
The default order is `foster,elrod,disk,principal_circle`.
With a [pair YAML](#save-a-configuration),
the list replaces the single `pc_method` for this invocation. The YAML
must allow Pc. See [method selection](advanced_pc.md) for `--method auto`,
`--methods all`, Monte Carlo and integration over the covered window.

`--out NEW_DIR` writes `pc.json` with ordered `estimates` per visit,
`encounters.csv` with per-visit results, `range.svg` and checksums.
Projected Monte Carlo rows include hits, trials, seed and interval limits.
Expected entry counts appear in `analysis.ephemeris`. For contact across a
window use [joint factors or paired draws](advanced_pc.md#contact-over-a-time-window).

Exit 4 preserves available results if a required estimator fails or a requested
local comparison has no visits. In that case, `no_screening_visit` means
the trajectories stayed outside the screen. `incomplete_screen` means
coverage was insufficient. Neither supplies a zero Pc. An ephemeris-only
calculation can still integrate the covered window without a local visit.

## Screen a directory

```sh
tracks=examples/screen
"$cli" catalog "$tracks/A.csv" --against "$tracks/catalog" --screen-radius-m 100
"$cli" compare-trajectories "$tracks/A.csv" "$tracks/proposed.csv" \
  --against "$tracks/catalog" --screen-radius-m 100 --json
```

Keep primary files outside the secondary directory. Both commands read
direct children with `.oem`, `.ocm`, `.xml`, `.kvn` or `.csv` extensions in filename
order. Extensions are case insensitive. A matching entry must resolve to
a readable regular file or the run stops with exit 3. The text and JSON
reports list ignored entries. Completeness covers the selected tracks only.
Each secondary needs a unique file stem and object ID. The ID comes from
the OEM `OBJECT_ID`, OCM `OBJECT_DESIGNATOR` or CSV file stem.

Use `--primary-radius-m` for both versions. Set `--secondary-radius-m`
for a uniform radius or `--radii FILE` for individual radii. The file
must cover every secondary ID, for example
`objects: [{id: B, radius_m: 3}, {id: C, radius_m: 4}]`.
For separate covariance series, pass `--primary-covariance FILE` and,
when applicable, `--proposed-covariance FILE`. A secondary file named
`B_cov.csv` supplies covariance for `B.csv`, `B.oem` or a single-segment
`B.ocm`. An unmatched series or a second source of covariance is an input error.

### Spacecraft identity

`compare-trajectories` checks the nominal and proposed spacecraft before
reading the secondary directory. Run `conjkit inspect FILE --json` to see
the available identifiers. A match requires at least one of these conditions.

- Both files give the same international designator, such as `2025-001A`.
  Conjkit recognizes a four-digit year, a hyphen, three digits and one to
  three uppercase letters in OEM `OBJECT_ID` or OCM `INTERNATIONAL_DESIGNATOR`.
  An explicit OCM international designator must use this format or a
  placeholder such as `UNKNOWN`.
- Both OCMs give the same `CATALOG_NAME` and `OBJECT_DESIGNATOR`. Decimal
  IDs ignore leading zeros within `SATCAT`, `NORAD` or `USSPACECOM`.
  Conjkit compares other catalog IDs exactly and keeps catalog names distinct.
- Both files use the same format and `ORIGINATOR`, omit the catalog name
  and give identical object IDs.

Conflicting identifiers or insufficient evidence in provider files cause
exit 2. Names, filenames and placeholders such as `UNKNOWN` cannot establish
a match. Pair screens reject self-comparisons even with different YAML
labels. A catalog rejects repeated spacecraft.

If either primary is CSV, the caller assumes the paths describe one
spacecraft. The JSON and CSV reports record `identity_match` as
`indeterminate` and `identity_basis` as `caller_assumed`. A verified pair
reports `same` and the matching field. JSON preserves each original ID,
including padding, with `null` for CSV.

### Interpret a comparison

For direct file arguments, `pc`, `catalog` and `compare-trajectories`
use a 1,000 m screening radius unless you specify `--screen-radius-m`.
Choose the threshold for your application. `screen` still requires an
explicit threshold. Pair YAML supplies its own threshold.

Each secondary has its own overlap. A comparison clips both paths to
the intersection of the nominal, proposed and secondary tracks. Check
the reported time bounds before interpreting a change. The label
compares whether the pair had **any** visit within the screening radius.

| Change | Nominal | Proposed |
| --- | --- | --- |
| `removed` | At least one visit | None |
| `introduced` | None | At least one visit |
| `inside_both` | At least one visit | At least one visit |
| `outside_both` | None | None |

Insufficient common coverage or unresolved screening on either path
gives `indeterminate`. Visit times and counts can differ under `inside_both`. Check each
visit for physical clearance and local Pc. A missing required Pc makes
the run incomplete even when the geometry determines the change.

`--out NEW_DIR` saves `catalog.json` or `comparison.json`, `summary.csv`
and checksums. Each JSON result contains the full pair screen for each
available path. The CSV reports resolved miss distances and computed
probabilities as separate counts and extrema. The closest approach and
largest local Pc can occur on different visits. Exit 4 retains the
other members if one lacks coverage. Invalid or ambiguous inputs stop
the command before publication.

## Save a configuration

```yaml
objects:
  - {id: A, ephemeris: A.csv, covariance: A_cov.csv, radius_m: 2}
  - {id: B, ephemeris: B.csv, covariance: B_cov.csv, radius_m: 3}
screening: {shape: sphere, radius_m: 100, max_gap_s: 10}
assessment: {compute_pc: required, pc_method: elrod, dependence: independent}
```

Paths resolve relative to the YAML file. Run `conjkit screen pair.yaml --out results`.
Use `frame` per CSV object for EME2000. To reuse physical properties,
omit both `radius_m` fields on the objects and set `catalog: radii.yaml`
at the top level. The catalog uses exact IDs, for example
`objects: [{id: A, radius_m: 2}, {id: B, radius_m: 3}]`. Each request still
selects two trajectories.

## Read the results

`conjunction` means a confirmed visit within the screen. `no_conjunction`
requires exclusion over the entire overlap. `indeterminate` means remaining
uncertainty prevents either conclusion. A known encounter can coexist with
missing coverage elsewhere. Inspect `complete`, `gaps` and `nominal_contact`.
These decisions concern the nominal interpolants. No physical motion error
bounds or operational clearance are implied.

By default the screen covers the available overlap. `full_coverage` is false
if the screen is incomplete or a requested boundary falls outside the overlap.
With `--require-full-coverage`, clipping also sets `screen_complete` and
`complete` to false. A confirmed visit or physical contact still stands.
Exclusions become `indeterminate` because the missing interval could
contain a closer approach. A missing required Pc alone sets `complete`
to false while preserving the geometry.

`--out` requires a new directory. `screen.json` includes the settings,
both object IDs, interval counts and diagnostics. `encounters.csv` contains
one row per retained candidate. Check the JSON for overall completion.
`range.svg` shows separation over the overlap and, when available, a closer
view of the nearest resolved visit.
`checksums.json` covers these three files. `--json` also prints the full
result on standard output.

- Times ending in `_ns` use integer nanoseconds from the shared origin
  (`elapsed`) or the TAI epoch (`TAI_1970`). JSON stores them as strings.
  Crossing and TCA brackets are inclusive. A missing entry or exit means
  the crossing was not bracketed on both sides.
- Miss distance, relative velocity and radial, transverse and normal (RTN)
  separation use the estimated minimum inside the TCA bracket.
  `tca_estimate_ns` rounds that estimate to the nearest nanosecond.
  `tca_offset_ns` is its fractional offset from the bracket's integer
  midpoint, rounded down before applying the offset. Vectors are secondary minus
  primary. RTN uses the primary's axes. At a knot the right-hand derivative
  is used, except at the final epoch. A negative clearance means nominal overlap.
- Exit 0 means the requested classifications succeeded. Exit 4 indicates
  incomplete work, including no overlap. Invalid options or data return 2,
  missing files return 3 and output failures return 6.

## Screen a pair from C++

Link `conjkit::study`. The [`Analysis` factories](../study/include/conjkit/pair_analysis.hpp)
check settings before evaluating a [two-track ledger](trajectory.md) with
explicit motion bounds. `geometry` needs only a screening sphere. Supply
`BodyRadii` for physical contact and clearance. `single` returns a local
probability in `Visit::pc`, and `comparison` fills `Visit::estimates` in the
requested order. Both probability factories require the two physical radii
and an explicit independence assertion.

```cpp
#include <conjkit/pair_analysis.hpp>
#include <array>

namespace ps = conjkit::pair_screen;

std::expected<ps::Result, ps::Failure> compare(const conjkit::trajectory::Ledger& ledger) {
    const conjkit::screen::Sphere sphere{100.};
    const ps::BodyRadii radii{{2.}, {3.}};
    const std::array methods{ps::Method::disk, ps::Method::foster};
    const auto analysis = ps::Analysis::comparison(
        sphere, radii, conjkit::encounter::Independent{}, methods);
    if (!analysis) return std::unexpected(analysis.error());
    return analysis->evaluate(ledger);
}
```

Each radius must be positive and finite, and the screen must cover the
combined radius. A comparison copies its nonempty list of distinct methods.
Inspect `Result::complete` and the reason on each unavailable estimate.
The [`Request` overload of `pair_screen::evaluate`](../study/include/conjkit/pair_screen.hpp)
remains available for existing callers and for external plane estimators.
Setting `prepare_plane` applies the same covariance requirements as disk to
`Visit::plane`. Check `Visit::plane_reason` when it is absent.

## Convert SP3 or SPK

The [optional converter](../tools/screen_extra.py) writes GCRF
state CSV with `tai_ns` timestamps. It does not generate covariance.
Use Python 3.9–3.12 and new output paths.

```sh
python3 -m venv build/orbits
build/orbits/bin/python -m pip install --only-binary=:all: --no-deps -r requirements/ephemerides.lock
build/orbits/bin/python -m pip check
build/orbits/bin/python tools/screen_extra.py sp3 orbits.sp3 \
  --satellite G01 --assume-itrs --out A.csv
build/orbits/bin/python tools/screen_extra.py spk orbit.bsp \
  --target -123 --assume-gcrf --start-tai 2025-01-01T00:00:00 \
  --stop-tai 2025-01-01T01:00:00 --step-s 10 --out B.csv
```

SP3-c/d support is limited to continuous observed GPS or TAI records in
recognized terrestrial realizations. `--assume-itrs` accepts the stated
realization as ITRS without realization corrections. Rotation uses the
pinned measured IERS-B table with a one-second margin at each end.
The last table epoch is February 6, 2026 at 00:00 UTC. Missing components,
flagged maneuvers and predictions are rejected.

SPK support requires a single Earth-centered J2000 segment spanning
the requested TAI interval. Confirm the provider's
[J2000 alignment](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/frames.html#ICRF%20vs%20J2000)
before using `--assume-gcrf`. Choose the sample step to resolve the
motion and check the interpolation error before interpreting a screen.
