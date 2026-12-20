<!--
@file messages.md
@brief Review a conjunction data message and track changes across one encounter.
@author Watson
-->

# Review conjunction messages

Run these examples from the repository root with `conjkit` on your path.
The commands read the [supported CDM 1.0 KVN and XML fields](../io/README.md#provider-cdms)
directly.

```sh
conjkit cdm examples/synthetic.cdm
conjkit cdm examples/synthetic.cdm --independent --radius-m 30 --explain
conjkit history examples/encounter_view/demo/cdms/TEST-1A-*.cdm \
  --independent --radius-m 30 --out revisions --html
```

The first command shows a 137 m miss and provider probability of collision
(Pc) of `1.00E-04`. The second estimates a local Pc of about `7.33833e-5`.
The reported difference is local minus provider. Check the provider's method,
radius and covariance conventions before interpreting a difference.

Local assessment and history reject duplicate or conflicting spacecraft
identifiers. They compare [scoped catalog IDs and international
designators](pair_screen.md#spacecraft-identity). Placeholder and nonstandard
international designators provide no match evidence. A provider-only
`cdm` report displays the decoded message without certifying the pair.

## Local assessment

Use `--independent` only when independent Gaussian position errors and
straight-line motion with constant covariance describe the encounter.
The [disk calculation](pc.md) uses the two states at the reported time of
closest approach (TCA) and the unscaled position blocks of both RTN
covariances. Provider scale factors remain visible and unapplied.
`--radius-m` supplies the **combined** positive hard-body radius in meters.
If omitted, the command uses the message's HBR comment when present.

Both objects need matching GCRF or EME2000 axes. The local calculation
requires at least 1 m/s relative speed and limits the TCA correction to
one second in either direction. It resolves UTC against the trajectory
reader's pinned offset table. Missing inputs or numerical failures leave
local Pc empty and preserve the provider evidence.

## Revision history

Supply files in any order or name one directory. The directory form reads
regular `.cdm`, `.kvn` and `.xml` files directly inside it, ignoring extension
case. Select a single encounter before running the comparison.

- Updates sort by UTC creation time. Equal times make the sequence ambiguous.
  For analysis by receipt time, see [provider replay](history.md).
- Each revision must preserve the originator and object order. Catalog,
  designator and international designator must match exactly for each
  object, including any leading zeros. The span from earliest to latest
  reported TCA must fit `--max-tca-shift-s` (default 60 seconds). These
  checks cannot distinguish encounters that share the same identifiers
  and close TCAs.
- Each update shows elapsed time and the signed TCA shift from its predecessor.
  Cross-date differences use the pinned UTC table to count leap seconds.
  Set `--max-gap-s` to flag longer intervals between updates. The default
  makes no assumption about delivery cadence.

## Orbit prediction history

For successive orbit predictions, put the issue time and
[pair configuration](../examples/screen/encounter.yaml) for each prediction
in a manifest. For example, `predictions.yaml` could contain two revisions.

```yaml
predictions:
  - created_utc: 2024-12-31T12:00:00Z
    pair: first/encounter.yaml
  - created_utc: 2024-12-31T18:00:00Z
    pair: updated/encounter.yaml
```

```sh
conjkit history --predictions predictions.yaml --out forecast --html
```

Pair paths resolve relative to the manifest. Each pair YAML supplies its
own ephemerides, screening radius, maximum sample gap, physical radii and
Pc settings. Keep the same ordered object IDs in all revisions. The
command checks the original OEM and OCM IDs even when a YAML label overrides
a name. It resolves catalog and international designators across the full
history. A later revision can establish a link missing from an earlier file.
Matching local IDs from separate catalogs need a shared international
designator. Set explicit IDs for CSV. Include `origin_utc` alongside
`created_utc` and `pair` to anchor zero elapsed time for `t_s` tracks.
Omit `origin_utc` for absolute epochs.

For overlapping inputs, the row includes the full pair `screen` with
coverage, visits and Pc diagnostics. Disjoint inputs produce a `no_overlap`
row with a null screen. The comparison uses a single confirmed visit with
a resolved minimum. No visit, multiple visits or incomplete geometry leave
the summary TCA, miss and Pc empty and return exit 4. The TCA span check
includes the outer bounds of all retained minimum brackets.

## Saved results

`--json` prints ordered `rows`. CDM rows include UTC labels, SI states, RTN covariance
matrices and position standard deviations in radial, transverse and normal
order. A missing Pc is `null`. A reported zero stays zero. If a nonzero
probability rounds to zero in binary64, `provider_pc` and `pc_difference`
are `null`. Read `provider_pc_token` for the original value.

`--out NEW_DIR` writes `cdm.json` and `cdm.csv` or `history.json` and
`history.csv`, plus checksums. Add `--html` for a local report or `--open`
to open it after writing. Exit 4 keeps all rows when a requested
calculation is unavailable or a creation gap exceeds its limit. Invalid
messages and ambiguous histories fail before publication.
