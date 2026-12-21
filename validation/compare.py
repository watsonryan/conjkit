#!/usr/bin/env python3
## @file compare.py
# @brief Compare pinned workbook scores and binary64 reference traces.
# @author Watson
"""Compare adjusted Pc2D workbook rows or exact CARA capture fields offline."""

import argparse
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import io
import json
import math
from pathlib import Path
import re
import struct
import subprocess
import sys

## @brief Column names of the tab-separated external engine trace.
TRACE_HEADER = "mode\tstatus\tfield\trow\tcolumn\ttype\tvalue\n"
## @brief Pinned external Git revision for the plane and workbook comparison.
CARA_COMMIT = "4d1d54e69f8c425084c6b9dba0ff76ed9201badd"
## @brief Digest of the original reference table, including historical candidates.
REPLAY_SHA256 = "a14cfcd971297eb2f15ebfba2a15736421e6673f49c6ae23514e582989f432c5"
## @brief Digest of the trusted list of fixture identities.
MANIFEST_SHA256 = "850e8f783de457a6892220fbf6c3352094883713e8bc7664f73aa0b0da2830e5"
## @brief Inclusive sensitivity cuts in ascending order.
THRESHOLDS = (1e-8, 1e-7, 1e-6, 1e-4)
## @brief Maximum accepted relative error on each adjusted case.
RTOL = 1e-12
## @brief Relative tolerance at which two plane probabilities agree.
#
# The pinned CARA plane routine requests this accuracy from its own adaptive integral in
# `PcCircle.m`, with the absolute floor below. Both values are fixed by that source. Neither was
# chosen from the measured differences.
AGREEMENT_RTOL = 1e-6
## @brief Absolute floor of the agreement tolerance, from the same integral.
AGREEMENT_ATOL = 1e-300
## @brief Process exit status corresponding to each report outcome.
EXIT = {"pass": 0, "fail": 1, "invalid": 2, "reference_unavailable": 3, "driver_failed": 4}


class ReferenceUnavailable(Exception):
    """A reference input could not be opened."""


## @brief Return the lowercase SHA-256 for the exact input bytes.
# @param data Exact bytes to hash.
# @return Hexadecimal SHA-256 digest.
def digest(data):
    return hashlib.sha256(data).hexdigest()


## @brief Distinguish unavailable inputs from present files that fail verification.
# @param path File expected in the reference bundle.
# @param expected Required hexadecimal digest, if supplied.
# @return Original bytes after verification.
def reference_bytes(path, expected=None):
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise ReferenceUnavailable(str(exc)) from exc
    if expected and digest(data) != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}")
    return data


## @brief Map a finite encoding to a monotone integer index with both zeros at zero.
# @param bits Unsigned integer representation of a finite double.
# @return Signed index used to measure spacing in representable numbers.
def rank(bits):
    raw = int(bits, 16)
    return (1 << 63) - raw if raw >= 1 << 63 else raw


## @brief Compare payloads before decoding so signed zeros and NaN payloads survive.
# @param ref_hex Original binary64 hexadecimal encoding.
# @param new_hex Candidate binary64 hexadecimal encoding.
# @return Identity and available numeric differences.
def bit_metrics(ref_hex, new_hex):
    result = dict(xor_hex=f"{int(ref_hex, 16) ^ int(new_hex, 16):016x}",
                  absolute_error=None, relative_error=None, ulp_distance=None)
    a, b = (struct.unpack(">d", bytes.fromhex(x))[0] for x in (ref_hex, new_hex))
    if math.isfinite(a) and math.isfinite(b):
        result["ulp_distance"] = abs(rank(ref_hex) - rank(new_hex))
        delta = abs(b - a)
        if math.isfinite(delta):
            result["absolute_error"] = delta
            if a and math.isfinite(delta / a):
                result["relative_error"] = delta / abs(a)
    return result


## @brief Reject invalid decimal probabilities and nonzero underflow to binary64 zero.
# @param token Decimal probability text.
# @return Finite double in the closed unit interval.
def probability(token):
    if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", token):
        raise ValueError("expected decimal probability")
    exact = Decimal(token)
    if not 0 <= exact <= 1:
        raise ValueError("probability outside [0,1]")
    rounded = float(token)
    if exact and rounded == 0:
        raise ValueError("probability underflow")
    return rounded


## @brief Decide whether a candidate agrees with a reference at the integration tolerance.
# @param expected Reference probability.
# @param observed Candidate probability.
# @return True when the difference is within the larger of the relative and absolute terms.
def agrees(expected, observed):
    return abs(observed - expected) <= max(AGREEMENT_ATOL, AGREEMENT_RTOL * abs(expected))


## @brief List the worksheet rows whose inclusive threshold decisions differ.
# @param pairs Worksheet row, reference probability and candidate probability of each case.
# @return Rows with a changed decision, keyed by threshold.
def flips(pairs):
    rows = {f"{threshold:.0e}": [] for threshold in THRESHOLDS}
    for index, expected, observed in pairs:
        for threshold in THRESHOLDS:
            if (expected >= threshold) != (observed >= threshold):
                rows[f"{threshold:.0e}"].append(index)
    return rows


## @brief Index selected Pc2D rows by ID and check completeness and uniqueness.
# @param data Entire CSV as bytes.
# @param ids Required fixture identifiers.
# @param reference Select the reference probability column.
# @param selected Workbook target to evaluate independently.
# @return Worksheet row and probability keyed by fixture ID.
def pc_rows(data, ids, *, reference=False, selected="Pc2D"):
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
    header = next(reader, [])
    required = {"id", "sheet_row", "target"} | ({"reference"} if reference else {"status", "disk"})
    if "" in header or len(set(header)) != len(header) or not required.issubset(header):
        raise ValueError("malformed Pc2D header")
    rows = {}
    seen = set()
    for values in reader:
        if len(values) != len(header):
            raise ValueError(f"wrong column count on line {reader.line_num}")
        row = dict(zip(header, values))
        key, target = row["id"], row["target"]
        if key not in ids or target not in ("Pc2D", "Pc2D_NoAdj") or (key, target) in seen:
            raise ValueError(f"unexpected or duplicate case on line {reader.line_num}")
        seen.add((key, target))
        if target != selected:
            continue
        if not reference and row["status"] != "ok":
            raise ValueError(f"no successful Pc2D result for {key}")
        if not re.fullmatch("[1-9][0-9]?", row["sheet_row"]):
            raise ValueError(f"invalid worksheet row for {key}")
        rows[key] = (int(row["sheet_row"]), probability(row["reference" if reference else "disk"]))
    if rows.keys() != ids:
        raise ValueError(f"expected {len(ids)} {selected} cases, found {len(rows)}")
    return rows


## @brief Verify the pinned manifest and optionally every original CDM and the workbook.
# @param args Parsed reference paths.
# @return Required IDs and count of raw files checked.
def fixture_ids(args):
    manifest = reference_bytes(args.handoff / "experiments/replay/fixtures.sha256", MANIFEST_SHA256)
    files = {}
    for line in manifest.decode().splitlines():
        sha, name = line.split()
        files[name] = sha
    ids = {name[:-4] for name in files if name.endswith(".cdm")}
    if len(ids) != 53:
        raise ValueError("incomplete fixture manifest")
    if args.fixtures:
        for name, sha in files.items():
            reference_bytes(args.fixtures / name, sha)
    return ids, len(files) if args.fixtures else 0


## @brief Score the 53 selected rows for relative accuracy and threshold crossings.
# @param args Parsed paths to the reference files and candidate.
# @return Report with per-row metrics and the aggregate decision.
def pc2d(args):
    ids, verified = fixture_ids(args)
    frozen = reference_bytes(args.handoff / "experiments/evidence/replay.csv", REPLAY_SHA256)
    selected = getattr(args, "selected", "Pc2D")
    reference = pc_rows(frozen, ids, reference=True, selected=selected)
    data = args.candidate.read_bytes()
    candidate = pc_rows(data, ids, selected=selected)
    return dict(target=selected, cara_commit=CARA_COMMIT, replay_sha256=REPLAY_SHA256,
                manifest_sha256=MANIFEST_SHA256, candidate_sha256=digest(data),
                raw_files_verified=verified, **score_probabilities(reference, candidate))


## @brief Score the same 53 verified case pairs against a workbook or captured engine.
# @param reference Message IDs mapped to worksheet rows and positive reference probabilities.
# @param candidate The same message IDs mapped to rows and candidate probabilities.
#
# The status is the strict reproduction of the reference at RTOL. The agreement record scores
# the same rows at the integration tolerance, so a reader sees both.
# @return Relative, absolute, bit and threshold comparisons for the complete set.
def score_probabilities(reference, candidate):
    if (len(reference) != 53 or candidate.keys() != reference.keys() or
            {i for i, p in reference.values() if p > 0} != set(range(2, 55))):
        raise ValueError("incomplete reference or candidate values")
    metrics = []
    for key in sorted(reference, key=reference.get):
        index, expected = reference[key]
        row, observed = candidate[key]
        if row != index:
            raise ValueError(f"incorrect sheet_row for {key}")
        a, b = (struct.pack(">d", x).hex() for x in (expected, observed))
        metrics.append(dict(id=key, sheet_row=index, reference=expected, disk=observed,
                            reference_hex=a, candidate_hex=b, **bit_metrics(a, b)))
        if metrics[-1]["relative_error"] is None:
            raise ValueError(f"unresolved relative error for {key}")
    changed = flips((m["sheet_row"], m["reference"], m["disk"]) for m in metrics)
    outside = [m["sheet_row"] for m in metrics if m["relative_error"] > RTOL]
    apart = [m["sheet_row"] for m in metrics if not agrees(m["reference"], m["disk"])]
    differences = [m for m in metrics if m["reference_hex"] != m["candidate_hex"]]
    agreement = dict(status="fail" if apart or any(changed.values()) else "pass",
                     relative_tolerance=AGREEMENT_RTOL, absolute_tolerance=AGREEMENT_ATOL,
                     within_tolerance=len(metrics) - len(apart), outside_rows=apart)
    return dict(status="fail" if outside or any(changed.values()) else "pass", count=len(metrics),
                identical=len(metrics) - len(differences), relative_tolerance=RTOL,
                within_tolerance=len(metrics) - len(outside), outside_tolerance=len(outside),
                outside_rows=outside, flip_rows=changed, agreement=agreement,
                differences=differences,
                worst_relative=max(metrics, key=lambda m: m["relative_error"]),
                worst_absolute=max(metrics, key=lambda m: m["absolute_error"]))


## @brief Read one capture with a mode declaration before its scalar field rows.
# @param data Tab-delimited capture as bytes.
# @return Scalar payloads keyed by location and status of each mode.
def trace_rows(data):
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
    if next(reader, []) != TRACE_HEADER.rstrip("\n").split("\t"):
        raise ValueError("expected capture TSV header")
    entries = {}
    modes = {}
    populated = set()
    for mode, status, field, row, col, kind, value in reader:
        key = mode, field, row, col
        if not mode.strip() or key in entries:
            raise ValueError(f"missing mode or duplicate trace entry on line {reader.line_num}")
        if field == "-":
            if (row, col, kind, value) != ("-", "-", "-", "-") or status not in (
                    "returned", "exception", "skipped_decode_failed"):
                raise ValueError(f"invalid mode status on line {reader.line_num}")
            modes[mode] = status
            entries[key] = ("status", status)
            continue
        if status != "returned" or modes.get(mode) != status or not field.strip():
            raise ValueError(f"missing field or inconsistent mode on line {reader.line_num}")
        if not all(re.fullmatch("[1-9][0-9]*", item) for item in (row, col)):
            raise ValueError("trace coordinates must be positive integers")
        if kind == "double" and re.fullmatch("[a-fA-F0-9]{16}", value):
            value = value.lower()
        elif kind != "logical" or value not in ("0", "1"):
            raise ValueError(f"invalid trace value on line {reader.line_num}")
        populated.add(mode)
        entries[key] = (kind, value)
    if not modes or any(s == "returned" and m not in populated for m, s in modes.items()):
        raise ValueError("empty trace or empty returned mode")
    return entries, modes


## @brief Report differences in reference field order, then any extra fields.
# @param reference Baseline TSV path.
# @param candidate New TSV path.
# @return Differences with both file digests and execution outcomes.
def trace(reference, candidate):
    original = reference_bytes(reference)
    new_data = candidate.read_bytes()
    baseline, ref_modes = trace_rows(original)
    current, new_modes = trace_rows(new_data)
    changes = []
    # Dict union preserves reference order and appends candidate-only fields.
    for key in baseline | current:
        if baseline.get(key) == current.get(key):
            continue
        mode, field, row, col = key
        a_kind, a = baseline.get(key, (None, None))
        b_kind, b = current.get(key, (None, None))
        if a is None:
            reason = "extra"
        elif b is None:
            reason = "missing"
        elif a_kind != b_kind:
            reason = "type"
        else:
            reason = "status" if a_kind == "status" else "value"
        change = dict(mode=mode, field=field, row=row, column=col, reason=reason,
                      reference_type=a_kind, candidate_type=b_kind, reference=a, candidate=b)
        if a_kind == b_kind == "double":
            change.update(bit_metrics(a, b))
        changes.append(change)
    status = "fail" if changes else "pass"
    if any(s != "returned" for modes in (ref_modes, new_modes) for s in modes.values()):
        status = "driver_failed"
    return dict(status=status, reference_sha256=digest(original), candidate_sha256=digest(new_data),
                reference_modes=ref_modes, candidate_modes=new_modes, differences=changes)


## @brief Require exactly the pinned case names and compare all four reference modes.
# @param args Parsed paths for the fixture manifest and two trace sets.
# @return Aggregate and per-case comparison outcomes.
def trace_set(args):
    ids, verified = fixture_ids(args)
    for folder in (args.reference, args.candidate):
        found = {path.stem for path in folder.glob("*.tsv")}
        if folder == args.reference and ids - found:
            raise ReferenceUnavailable(f"missing reference cases {sorted(ids - found)}")
        if found != ids:
            raise ValueError(f"{folder} has missing {sorted(ids - found)} and extra {sorted(found - ids)}")
    cases = {}
    for key in sorted(ids):
        name = key + ".tsv"
        record = trace(args.reference / name, args.candidate / name)
        if record["reference_modes"].keys() != {"decoded", "rawDefault", "crossOff", "forcedThree"}:
            raise ValueError(f"{name} must contain all four reference modes")
        cases[key] = record
    failures = [key for key, row in cases.items() if row["status"] == "fail"]
    drivers = [key for key, row in cases.items() if row["status"] == "driver_failed"]
    return dict(status="driver_failed" if drivers else "fail" if failures else "pass",
                manifest_sha256=MANIFEST_SHA256, raw_files_verified=verified,
                failed_cases=failures, driver_failures=drivers, count=len(cases), cases=cases)


## @brief Recalculate native observations for all calls in one pinned engine study.
# @param args Parsed reference paths, driver and execution profile.
# @return Complete comparison or explicit native execution failure.
def native(args):
    if __package__:
        from . import native_trace
    else:
        import native_trace
    try:
        return native_trace.audit(args)
    except subprocess.SubprocessError as error:
        return dict(status="driver_failed", error=str(error))


## @brief Print a JSON report and return a distinct exit code for each outcome.
# @param argv Command-line arguments or None to read the process arguments.
# @return Exit code corresponding to the printed report.
def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(required=True)
    pc = commands.add_parser("pc2d", help="score 53 forced adjusted workbook rows")
    raw = commands.add_parser("pc2d-raw", help="score 53 unadjusted workbook rows separately")
    batch = commands.add_parser("trace-set", help="compare matched directories of 53 TSVs")
    for parser in (pc, raw, batch):
        parser.add_argument("--handoff", type=Path, required=True, help="reference bundle root")
        parser.add_argument("--fixtures", type=Path, help="verify raw CDMs and workbook in this directory")
    for parser, selected in ((pc, "Pc2D"), (raw, "Pc2D_NoAdj")):
        parser.add_argument("candidate", type=Path)
        parser.set_defaults(run=pc2d, selected=selected)
    binary = commands.add_parser("trace", help="compare one pair of hexadecimal capture TSVs")
    for parser in (binary, batch):
        parser.add_argument("reference", type=Path)
        parser.add_argument("candidate", type=Path)
    binary.set_defaults(run=lambda a: trace(a.reference, a.candidate))
    batch.set_defaults(run=trace_set)
    executable = commands.add_parser("native", help="compare fresh native calls with a pinned capture")
    executable.add_argument("--engine", choices=("matlab", "octave"), required=True)
    executable.add_argument("--mode", choices=("plane", "full"), required=True)
    executable.add_argument("--workers", type=int, default=3)
    for name in ("driver", "fixtures", "handoff", "reference"):
        executable.add_argument("--"+name, type=Path, required=True)
    executable.set_defaults(run=native)
    args = cli.parse_args(argv)
    try:
        report = args.run(args)
    except ReferenceUnavailable as exc:
        report = dict(status="reference_unavailable", error=str(exc))
    except (OSError, ValueError, csv.Error, InvalidOperation) as exc:
        report = dict(status="invalid", error=str(exc))
    print(json.dumps(report, sort_keys=True, allow_nan=False, indent=2))
    return EXIT[report["status"]]


if __name__ == "__main__":
    # Reuse this module's exception types across the lazy native comparison import.
    sys.modules.setdefault("compare", sys.modules[__name__])
    raise SystemExit(main())
