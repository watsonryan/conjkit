#!/usr/bin/env python3
## @file selector_planes.py
# @brief Independently check both automatic disk stages from the 53 original CDMs.
# @author Watson
"""Verify native selector plane probabilities with and without shared density uncertainty."""
import argparse
from decimal import Context, Decimal, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
import json
import math
from pathlib import Path
import re
import subprocess

if __package__:
    from . import compare, generate, moments, native_trace, orbital, precision, projection, release
else:
    import compare
    import generate
    import moments
    import native_trace
    import orbital
    import precision
    import projection
    import release

## @brief Ordered automatic calls and their required density-correlation settings.
MODES = {"rawDefault": True, "crossOff": False}
## @brief Required fractional tolerance with no absolute floor.
LIMIT = Decimal(str(compare.RTOL))


## @brief Parse a finite binary64 component and reject silent underflow.
# @param token One original decimal literal.
# @return Exactly represented binary64 input.
def component(token):
    if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", token):
        raise ValueError("invalid density component")
    value = float(token)
    if not math.isfinite(value) or (value == 0 and Decimal(token)):
        raise ValueError("density component outside binary64 range")
    return Decimal.from_float(value)


## @brief Decode the two complete shared density parameter sets by object in pinned KVN bytes.
# @param data Verified original message, including nominal RTN sensitivity vectors.
# @return Two pairs of dimensionless uncertainty and position sensitivity in meters.
def density(data):
    sigma = "COMMENT DCP Density Forecast Uncertainty"
    position = "COMMENT DCP Sensitivity Vector RTN Pos"
    velocity = "COMMENT DCP Sensitivity Vector RTN Vel"
    units = {position: ("[m]",), velocity: ("[m/s]", "[m/sec]")}
    objects = []
    for line in data.decode("utf-8-sig").splitlines():
        name, separator, value = line.partition("=")
        name = name.strip()
        if name == "OBJECT":
            if len(objects) == 2 or value.strip() != f"OBJECT{len(objects)+1}":
                raise ValueError("unexpected object order")
            objects.append({})
        if not name.startswith("COMMENT DCP "):
            continue
        if not objects or not separator or name in objects[-1]:
            raise ValueError("misplaced or repeated density field")
        tokens = value.split()
        if name == sigma and len(tokens) == 1:
            uncertainty = component(tokens[0])
            if uncertainty < 0:
                raise ValueError("negative forecast uncertainty")
            objects[-1][sigma] = uncertainty
        elif name in units and len(tokens) == 4 and tokens[-1] in units[name]:
            objects[-1][name] = tuple(map(component, tokens[:3]))
        else:
            raise ValueError(f"malformed density field or units for {name}")
    if len(objects) != 2 or any(len(obj) != 3 for obj in objects):
        raise ValueError("expected two complete density responses")
    return [(obj[sigma], obj[position]) for obj in objects]


## @brief Project two independent position blocks and remove the shared-driver cross terms.
# @param row Decoded SI radius, states and RTN covariance blocks.
# @param responses Two original density responses in object order.
# @return Two planes in the same Householder basis for the disk moment calculation.
def project(row, responses):
    independent = projection.project(row)
    with localcontext(Context(prec=projection.PRECISION, rounding=ROUND_HALF_EVEN)):
        values = tuple(map(Decimal.from_float, row))
        axes = projection._axes([values[i+12] - values[i] for i in range(4, 7)])
        projected = []
        for index, (sigma, response) in enumerate(responses):
            start = 1 + index*12
            r, v = values[start:start+3], values[start+3:start+6]
            radial = projection._unit(r, "radius vector")
            normal = projection._unit(projection._cross(r, v), "angular momentum")
            transverse = projection._unit(projection._cross(normal, radial), "transverse axis")
            inertial = [projection._dot(axis, response) for axis in zip(radial, transverse, normal)]
            projected.append([sigma * projection._dot(axis, inertial) for axis in axes])
        (u, v), (s, t) = projected
        x, y, a, b, c, radius = independent
        # Relative covariance is C1 + C2 minus both orientations of the cross block.
        corrected = (x, y, a - 2*u*s, b - u*t - v*s, c - 2*v*t, radius)
        return dict(rawDefault=corrected, crossOff=independent)


## @brief Compare exact binary64 observations to the unrounded Decimal reference.
# @param actual Native disk mass.
# @param reference Independent Decimal moment result.
# @return Numerical errors, inclusive relative test and four inclusive decision checks.
def measure(actual, reference):
    if type(actual) is not float or not 0 < actual <= 1:
        raise generate.DriverFailed("missing or invalid native probability")
    value = Decimal.from_float(actual)
    error = abs(Fraction(value) - Fraction(reference))
    cuts = [dict(cut=cut, actual=actual >= cut, reference=reference >= Decimal.from_float(cut))
            for cut in compare.THRESHOLDS]
    with localcontext(Context(prec=64, rounding=ROUND_HALF_EVEN)):
        return dict(actual=str(value), reference=str(reference), absolute_error=str(abs(value-reference)),
                    relative_error=str(precision.relative(value, reference)),
                    within=error <= Fraction(reference)*Fraction(LIMIT), cuts=cuts,
                    decisions_match=all(c["actual"] == c["reference"] for c in cuts))


## @brief Require a successful automatic plane call and verify the selected mass for code 10.
# @param call Parsed native automatic invocation.
# @param name Expected automatic mode.
# @param reference Decimal disk mass under that mode.
# @return Plane and applicable selection comparisons.
def check(call, name, reference):
    if (call["name"] != name or call["density"] is not MODES[name] or
            call["status"] != "returned" or not call["stages"] or not call["code"]):
        raise generate.DriverFailed(f"missing or incorrect {name} invocation")
    stage = call["stages"][0]
    if (stage["name"] != "plane" or stage["code"] != 10 or not stage["attempted"] or
            not stage["success"] or (call["code"] == 10 and call["pc"] != stage["pc"])):
        raise generate.DriverFailed(f"failed or inconsistent {name} plane")
    return dict(code=call["code"], plane=measure(stage["pc"], reference),
                selected=measure(call["pc"], reference) if call["code"] == 10 else None)


## @brief Score the complete batch, retaining separate denominators for plane selections.
# @param rows Per-row observations in worksheet order.
# @param name One automatic invocation.
# @return Totals, worst error and pass status including every threshold decision.
def summarize(rows, name):
    planes = [row[name]["plane"] for row in rows]
    selected = [row[name]["selected"] for row in rows if row[name]["selected"] is not None]
    cuts = [cut for plane in planes for cut in plane["cuts"]]
    worst = max(rows, key=lambda row: Decimal(row[name]["plane"]["relative_error"]))
    ok = all(p["within"] and p["decisions_match"] for p in planes + selected)
    return dict(status="pass" if ok else "fail", compared=len(planes),
                within_tolerance=sum(p["within"] for p in planes),
                thresholds_matched=sum(c["actual"] == c["reference"] for c in cuts),
                thresholds_compared=len(cuts), selected=len(selected),
                selected_within_tolerance=sum(p["within"] for p in selected),
                worst_relative=worst[name]["plane"]["relative_error"],
                worst_sheet_row=worst["sheet_row"])


## @brief Execute both selector settings on each verified input without any external engine.
# @param args Required local handoff, fixture and executable paths.
# @return Complete comparison and input identities, with every numerical discrepancy preserved.
def audit(args):
    cases, digests, _ = orbital.inputs(args)
    driver_hash = compare.digest(args.driver.read_bytes())
    rows = []
    for number, (key, values) in sorted(cases.items()):
        filename = key + ".cdm"
        raw = compare.reference_bytes(args.fixtures / filename, digests[filename])
        responses = density(raw)
        planes = project(values, responses)
        native = native_trace.run(args.driver, raw, key, "full")
        decoded = native["decoded"]
        if ([decoded[f"inputs.{i}"] for i in range(1, 26)] != values or
                [decoded["sigp"], decoded["sigs"]] != [s for s, _ in responses]):
            raise generate.DriverFailed(f"incorrect native inputs at row {number}")
        row = dict(sheet_row=number, id=key, cdm_sha256=digests[filename])
        for i, name in enumerate(MODES):
            row[name] = check(native["calls"][i], name, moments.disk(*planes[name]))
        rows.append(row)
    if compare.digest(args.driver.read_bytes()) != driver_hash:
        raise generate.DriverFailed("driver changed during the study")
    summary = {name: summarize(rows, name) for name in MODES}
    passed = all(item["status"] == "pass" for item in summary.values())
    return dict(status="pass" if passed else "fail", count=len(rows), summary=summary,
                relative_tolerance=str(LIMIT), rows=rows, driver_sha256=driver_hash,
                manifest_sha256=compare.MANIFEST_SHA256, replay_sha256=compare.REPLAY_SHA256,
                workbook_sha256=digests[generate.WORKBOOK], cara_commit=compare.CARA_COMMIT)


## @brief Write the detailed evidence and print the comparison summary.
# @param argv Optional command arguments.
# @return Standard comparison exit code for success, disagreement or unavailable evidence.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for field in ("handoff", "fixtures", "driver", "output"):
        parser.add_argument("--" + field, required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        report = audit(args)
    except compare.ReferenceUnavailable as exc:
        report = dict(status="reference_unavailable", error=str(exc))
    except (generate.DriverFailed, subprocess.SubprocessError, ArithmeticError) as exc:
        report = dict(status="driver_failed", error=str(exc))
    except release.INVALID as exc:
        report = dict(status="invalid", error=str(exc))
    release.save(args.output, report)
    print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2, sort_keys=True))
    return compare.EXIT[report["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
