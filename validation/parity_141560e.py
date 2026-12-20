## @file parity_141560e.py
# @brief Verify the complete worksheet comparison against the frozen 141560e discrepancies.
# @author Watson
"""Check reproduction independently of numerical equivalence. Never dispatch workers."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import struct

## @brief Digest of the independently frozen 53-row input and result inventory.
PIN = "950dafb664889abd096347a931bf4c99c68413502ce3d55ef0fccd9333c25412"
## @brief Frozen study comparisons, including forced inapplicable stages.
RUNS = ("plane", "reduced", "integrated", "selected")
## @brief Frozen relative tolerances in stage order.
LIMITS = (1e-12, 1e-3, 1e-3)
## @brief Inclusive research comparisons in ascending order.
CUTS = (1e-8, 1e-7, 1e-6, 1e-4)


## @brief Return the immutable worksheet expectations, independent of the submitted report.
# @return Records keyed by integer worksheet row.
def roster():
    raw = Path(__file__).with_name("expected_141560e.csv").read_bytes()
    if hashlib.sha256(raw).hexdigest() != PIN:
        raise ValueError("unexpected 141560e roster digest")
    rows = list(csv.DictReader(line for line in raw.decode().splitlines() if not line.startswith("#")))
    by_number = {int(row["row"]): row for row in rows}
    if len(rows) != 53 or set(by_number) != set(range(2, 55)):
        raise ValueError("invalid frozen roster")
    return by_number


## @brief Bind all worksheet probabilities, counts, intervals and flags together.
# @param reference One complete record from the verified workbook.
# @return Canonical reference digest.
def reference_hash(reference):
    data = json.dumps(reference, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(data.encode()).hexdigest()


## @brief Reject duplicate JSON fields, including overwritten evidence.
# @param pairs Keys and values in wire order.
# @return Unique dictionary.
def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate evidence key")
    return result


## @brief Score one case, preserving unknown stage failures and the forced/adopted distinction.
# @param row One fresh analytical report row.
# @param expected Independent identity and original observation.
# @param lane Either the original or the single-rounding SI decoder.
# @return Four comparisons with all cuts and any differences from the pinned observations.
def compare_row(row, expected, lane):
    n = int(expected["row"])
    ref, actual = row["reference"], row["actual"]
    if (row["key"] != expected["message"] or row["seed"] != 0x434A4B00+n or
            reference_hash(ref) != expected["reference"]):
        raise ValueError(f"input or reference mismatch on row {n}")
    selected = next((i for i, flag in enumerate(ref["flags"]) if not flag), 2)
    frozen = [struct.unpack(">d", bytes.fromhex(bits))[0] for bits in expected[lane].split()]
    if len(actual["stages"]) != 3 or len(actual["flags"]) != 3:
        raise ValueError(f"missing stage on row {n}")
    records, changes = [], []
    checks = dict(method=int(expected["method"]), review=expected["review"] == "1",
                  attempted=[bit == "1" for bit in expected["attempted"]],
                  flags=list(map(int, expected["flags"].split())))
    for name, value in checks.items():
        if actual[name] != value:
            changes.append(dict(row=n, field=name, expected=value, actual=actual[name]))
    for j, name in enumerate(RUNS):
        index = selected if j == 3 else j
        target, bound = ref["stages"][index], LIMITS[index]
        observed = actual["adopted"] if j == 3 else actual["stages"][j]
        available = type(observed) in (float, int) and math.isfinite(observed) and 0 <= observed <= 1
        difference = abs(observed-target) if available else None
        within = available and difference <= bound*target
        flips = [cut for cut in CUTS if available and (observed >= cut) != (target >= cut)]
        expected_flips = [cut for cut in CUTS if (frozen[j] >= cut) != (target >= cut)]
        expected_pass = expected["accuracy"][j] == "1"
        identical = available and observed == frozen[j]
        bits = struct.pack(">d", observed).hex() if available else None
        reference_bits = struct.pack(">d", target).hex()
        record = dict(row=n, run=name, reference=target, actual=observed, frozen=frozen[j],
                      identical_to_frozen=identical, actual_bits=bits, reference_bits=reference_bits,
                      absolute=difference, relative=difference/target if available else None,
                      ulps=abs(int(bits, 16)-int(reference_bits, 16)) if available else None,
                      tolerance=bound, within=within, flags=actual["flags"][index],
                      decisions=[None if not available else observed >= cut for cut in CUTS],
                      flips=flips, selected_code=actual["method"], review=actual["review"])
        records.append(record)
        if (not identical or within != expected_pass or flips != expected_flips or
                row["passed"][name] is not within or row["decisions"]["flips"][name] != flips):
            changes.append(dict(record, expected_pass=expected_pass, expected_flips=expected_flips))
    return records, changes


## @brief Require every case and run, even where equivalence is known to fail.
# @param doc Saved unsampled orbital report.
# @param lane Decoder used to produce the report.
# @return Full cell matrix and separate reproduction and equivalence statuses.
def verify(doc, lane):
    expected = roster()
    rows = {r["row"]: r for r in doc["rows"]}
    if (doc["total"] != 53 or len(doc["rows"]) != 53 or rows.keys() != expected.keys() or
            doc["trials"] != 0 or doc["deferred"] or doc["cuts"] != list(CUTS) or
            doc["tolerances"] != list(LIMITS)):
        raise ValueError("unexpected worksheet roster, trial count, cuts or tolerances")
    cells, differences = [], []
    for n, entry in expected.items():
        records, changes = compare_row(rows[n], entry, lane)
        cells.extend(records)
        differences.extend(changes)
    counts = {name: sum(r["within"] for r in cells if r["run"] == name) for name in RUNS}
    if any(doc["summary"][name] != count for name, count in counts.items()):
        differences.append(dict(field="summary", recomputed=counts))
    return dict(lane=lane, reproduction=not differences, numerical_equivalence=all(
        cell["within"] and not cell["flips"] for cell in cells), cuts=CUTS, counts=counts,
                changes=differences, cells=cells)


## @brief Check a saved report and write the complete matrix to stdout.
# @return Zero only for a reproduced matrix. Numerical equivalence has its own status.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--lane", required=True, choices=("original", "si"))
    args = parser.parse_args()
    try:
        result = verify(json.loads(args.report.read_bytes(), object_pairs_hook=unique), args.lane)
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2, allow_nan=False))
    return int(not result["reproduction"])


if __name__ == "__main__":
    raise SystemExit(main())
