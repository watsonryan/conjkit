<!--
@file ocm.md
@brief Supported OCM inputs for trajectory screening and probability calculations.
@author Watson
-->
# Screen orbit comprehensive messages

Use a CCSDS OCM 3.0 key-value notation (KVN) file wherever a trajectory command
takes a file. The first keyword must be `CCSDS_OCM_VERS`. The reader preserves
leading zeros in `OBJECT_DESIGNATOR`. Run this example from the repository
root to check the usable span, covariance coverage and orbit determination
epoch before screening.

```sh
tracks=examples/tracss/tracks
conjkit inspect "$tracks/001.ocm" --json
conjkit closest "$tracks/001.ocm" "$tracks/002.ocm"
conjkit screen "$tracks/001.ocm" "$tracks/002.ocm" --screen-radius-m 1000 \
  --primary-radius-m 2 --secondary-radius-m 3 --independent --json
```

The usable interval runs from 1 to 9 s after `EPOCH_TZERO`. The minimum
separation is 30 m at 5 s. With independent object errors and a 5 m combined
hard-body radius, the local disk Pc is about 0.00169977.

From C++, link `conjkit::trajectory_readers` and include
`<conjkit/io/readers.hpp>`. The command-line tool uses the same reader.

```cpp
auto message = conjkit::io::parse_ocm_kvn(bytes, table);
if (!message) report(message.error().line, message.error().reason);
```

Supply your own `io::OffsetTable` of UTC offsets. A successful read holds
SI states and covariances with TAI epochs in `message->trajectory`. Bind it
to a `trajectory::NativeSource` for `trajectory::normalize_mixed`. The usable
limits are in `first` and `last`.

## Supported data

- Use `TIME_SYSTEM = UTC` and an absolute `EPOCH_TZERO`. Epochs in the histories,
  usable limits and `OD_EPOCH` may be UTC labels or signed decimal seconds from
  that origin. The reader preserves up to nine fractional digits. Its UTC table
  covers 1972-01-01 through 2027-06-27.
- Supply Earth-centered `CARTPV` or `CARTPVA` states in GCRF or EME2000. Units
  are km, km/s and km/s². Conjkit uses cubic Hermite interpolation of position
  and velocity for screening. It checks acceleration fields but does not use
  them. If present, `INTERPOLATION` must be `HERMITE` and
  `INTERPOLATION_DEGREE` must be `3`.
- State epochs must increase strictly across all `TRAJ` sections, including
  padding and samples outside the screening window. A repeated epoch is
  invalid even when both states agree. States must already include any maneuvers.
- Each segment's full state span is usable by default. Set `USEABLE_START_TIME`
  and `USEABLE_STOP_TIME` to exclude padding. Gaps remain uncovered.
- If supplied, pair one `COV` section per `TRAJ` section in order with identical
  epochs. Each row holds the epoch and the lower triangle (`LTM`) in row order.
  Use six values for `CARTP` or 21 for `CARTPV`. Conjkit multiplies all entries
  by 10⁶ to obtain m², m²/s and m²/s². `CARTP` supplies only the position
  covariance. Either layout supports local Pc. The default [ephemeris
  entry count](advanced_pc.md#expected-inward-entries) requires `CARTPV`.
  For two `CARTP` inputs, `--ephemeris-model position-only` assumes zero
  relative velocity dispersion conditional on relative position.
- Use the state frame or frozen `RSW_INERTIAL` or `TNW_INERTIAL` covariance axes.
  At each sample, the first axis follows position (RSW) or velocity (TNW).
  The third follows position crossed with velocity. Conjkit rotates all
  supplied covariance blocks before interpolation. Velocity errors are
  components in the frozen axes, so the rotation has no frame-rate term.
  For each block M, Conjkit computes λI + R(M − λI)Rᵀ with a scalar diagonal
  shift λ. This preserves isotropic blocks exactly, including zero velocity
  variance. The position–velocity block retains all nine entries. Rotation
  does not clip eigenvalues.

The reader implements this subset of [CCSDS 502.0-B-3, section 6](https://ccsds.org/Pubs/502x0b3e1.pdf)
and the paired histories in the [TraCSS OCM specification, sections 5 and 7](https://space.commerce.gov/wp-content/uploads/2026/01/TraCSS_SE_SPEC_002_v2.1.pdf).
It does not validate the entire message or support XML OCM.
[The regression tests](../tests/ocm_cli.py) use synthetic encounters.
