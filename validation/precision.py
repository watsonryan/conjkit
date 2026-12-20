#!/usr/bin/env python3
## @file precision.py
# @brief Separate projection and integration differences on verified adjusted disk cases.
# @author Watson
"""Audit a fresh native candidate with Decimal projection and disk moments."""

import argparse
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
import json
from pathlib import Path
import sys

if __package__:
    from . import compare, generate, moments, projection
else:
    import compare
    import generate
    import moments
    import projection


## @brief Geometry fields in the moment evaluator's argument order, using SI.
PLANE = ("mean_x_m", "mean_y_m", "xx_m2", "xy_m2", "yy_m2", "radius_m")


## @brief Compare two strictly positive disk probabilities.
# @param value Calculated mass under test.
# @param reference Denominator for the absolute relative difference.
# @return Nonnegative relative difference, retaining small exponents.
def relative(value, reference):
    if any(not p.is_finite() or not 0 < p <= 1 for p in (value, reference)):
        raise ArithmeticError("unresolved or invalid disk probability")
    with localcontext() as context:
        context.prec = 64
        return abs(value - reference) / reference


## @brief Test if one value can satisfy both inclusive relative tolerances.
# @param first Positive independent mathematical probability.
# @param second Positive workbook value.
# @return True if the real-valued intervals are disjoint, using exact rational endpoints.
def disjoint(first, second):
    low, high = sorted((Fraction(first), Fraction(second)))
    tolerance = Fraction(str(compare.RTOL))
    return low * (1 + tolerance) < high * (1 - tolerance)


## @brief Summarize a complete batch of independently evaluated adjusted cases.
# @param cases Verified worksheet numbers mapped to fixture IDs and SI input vectors.
# @param records Fresh native driver results, in worksheet order.
# @param reference Pinned fixture IDs mapped to worksheet numbers and probabilities.
# @return Per-row masses and absolute relative differences, and worst cases by stage.
def audit(cases, records, reference):
    if not cases or len(cases) != len(reference) or len(cases) != len(records):
        raise ValueError("incomplete precision audit")
    for number, record in zip(sorted(cases), records):
        key, values = cases[number]
        if (number != record["sheet_row"] or key != record["id"] or
                reference[key][0] != number or record["radius_m"] != values[0]):
            raise ValueError(f"incorrect fixture identity or radius at row {number}")
        if record["status"] != "ok":
            raise generate.DriverFailed(f"row {number}: {record['status']}")

    rows, incompatible, flips = [], [], []
    for record in records:
        number = record["sheet_row"]
        key, values = cases[number]
        native = Decimal.from_float(float(record["disk"]))
        baseline = Decimal.from_float(reference[key][1])
        try:
            full = moments.disk(*projection.project(values))
            rounded = moments.disk(*(Decimal.from_float(float(record[k])) for k in PLANE))
        except (ArithmeticError, ValueError) as exc:
            raise ArithmeticError(f"high precision calculation failed at row {number}: {exc}") from exc
        errors = {"integration": relative(native, rounded),
                  "projection": relative(rounded, full),
                  "native_to_full": relative(native, full),
                  "full_to_workbook": relative(full, baseline),
                  "native_to_workbook": relative(native, baseline)}
        if disjoint(full, baseline):
            incompatible.append(number)
        if any((native >= cut) != (full >= cut)
               for cut in map(Decimal.from_float, compare.THRESHOLDS)):
            flips.append(number)
        rows.append(dict(sheet_row=number, id=key, native=str(native), full=str(full),
                         rounded_plane=str(rounded), workbook=str(baseline),
                         relative={name: str(value) for name, value in errors.items()}))

    tolerance = Decimal(str(compare.RTOL))
    summary = {}
    for name in rows[0]["relative"]:
        metrics = [(Decimal(row["relative"][name]), row["sheet_row"]) for row in rows]
        error, sheet = max(metrics, key=lambda item: item[0])
        summary[name] = dict(worst_relative=str(error), worst_sheet_row=sheet,
                             within_tolerance=sum(value <= tolerance for value, _ in metrics))
    passed = not flips and all(summary[key]["within_tolerance"] == len(rows)
                               for key in ("integration", "projection", "native_to_full"))
    return dict(count=len(rows), relative_tolerance=str(tolerance), rows=rows, summary=summary,
                incompatible_rows=incompatible, math_flip_rows=flips,
                math_status="pass" if passed else "fail")


## @brief Run the Decimal audit separately from the binary64 workbook acceptance test.
# @param argv Optional argument list without the script name.
# @return Zero for completion, one for a failed required math check, two for invalid data, three for missing references
# or four if a method cannot produce a result.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--handoff", type=Path, required=True)
    parser.add_argument("--fixtures", type=Path, required=True)
    parser.add_argument("--driver", type=Path, required=True)
    parser.add_argument("--require-math", action="store_true",
                        help="Fail on any mathematical stage mismatch or threshold change")
    args = parser.parse_args(argv)
    try:
        cases = generate.requests(args.handoff, args.fixtures)
        records = generate.evaluate(args.driver, cases)
        archived = compare.reference_bytes(args.handoff / "experiments/evidence/replay.csv",
                                           compare.REPLAY_SHA256)
        reference = compare.pc_rows(archived, {key for key, _ in cases.values()}, reference=True)
        report = audit(cases, records, reference)
        report.update(status="completed", manifest_sha256=compare.MANIFEST_SHA256,
                      replay_sha256=compare.REPLAY_SHA256, cara_commit=compare.CARA_COMMIT,
                      driver_sha256=compare.digest(args.driver.read_bytes()))
    except compare.ReferenceUnavailable as exc:
        report = dict(status="reference_unavailable", error=str(exc))
    except (generate.DriverFailed, ArithmeticError) as exc:
        report = dict(status="driver_failed", error=str(exc))
    except (ValueError, OSError, KeyError, csv.Error) as exc:
        report = dict(status="invalid", error=str(exc))
    print(json.dumps(report, sort_keys=True))
    if report["status"] != "completed":
        return compare.EXIT[report["status"]]
    return 1 if args.require_math and report["math_status"] != "pass" else 0


if __name__ == "__main__":
    raise SystemExit(main())
