#!/usr/bin/env python3
## @file generate.py
# @brief Generate adjusted Pc2D candidates from independently verified source messages.
# @author Watson
"""Run the conjkit driver on the 53 pinned CDMs. CSV goes to stdout and JSON to stderr."""

import argparse
import csv
from decimal import Decimal, DecimalException, InvalidOperation, localcontext
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree
import zipfile

if __package__:
    from . import compare
else:
    import compare


## @brief External workbook verified alongside the original messages.
WORKBOOK = "CARA_PcMethod_Test_Conjunctions.xlsx"
## @brief SI geometry emitted on successful encounter preparation.
GEOMETRY = ["offset_s", "speed_mps", "miss_m", "mean_x_m", "mean_y_m", "xx_m2", "xy_m2", "yy_m2"]
## @brief Returned mass and diagnostics, present only when the disk calculation succeeds.
ESTIMATE = ["sigma_major_m", "sigma_minor_m", "evaluations", "refinement_delta", "disk"]


## @brief Worker execution, framing or response failure.
class DriverFailed(Exception):
    """The driver did not return a complete, well-formed response."""


## @brief Parse a single numeric value from the pinned KVN subset.
# @param fields Recognized keys within one header or object segment.
# @param name Required field name.
# @param unit Required unit inside square brackets.
# @param scale Multiplicative conversion from stated units to SI.
# @return Finite SI value.
def quantity(fields, name, unit, scale=1):
    parts = fields.get(name, "").split()
    if (len(parts) != 2 or parts[1] != f"[{unit}]" or
            not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", parts[0])):
        raise ValueError(f"missing or malformed {name} [{unit}]")
    # Preserve every digit during integer unit scaling, even near a rounding midpoint.
    try:
        with localcontext() as context:
            context.prec = len(parts[0]) + len(str(scale))
            token = Decimal(parts[0])
            number = float(token * scale)
    except DecimalException as exc:
        raise ValueError(f"{name} outside decimal range") from exc
    if not math.isfinite(number) or (number == 0 and token):
        raise ValueError(f"{name} outside binary64 range")
    return number


## @brief Extract only the original fixture fields needed by the forced disk run.
# @param key Verified CDM filename stem.
# @param data Hash-checked original CDM bytes.
# @return Combined radius and two SI states with RTN position covariance lower triangles.
def decode(key, data):
    axes = "XYZ"
    covariance = ("CR_R", "CT_R", "CT_T", "CN_R", "CN_T", "CN_N")
    needed = {"MESSAGE_ID", "COMMENT HBR", "REF_FRAME", "OBJECT", *axes,
              *(axis + "_DOT" for axis in axes), *covariance}
    parts = [{}]
    for line in data.decode("utf-8-sig").splitlines():
        name, separator, value = line.partition("=")
        name = name.strip()
        if not separator or name not in needed:
            continue
        if name == "OBJECT":
            parts.append({})
        if name in parts[-1]:
            raise ValueError(f"duplicate {name}")
        parts[-1][name] = value.strip()
    if len(parts) != 3 or parts[0].get("MESSAGE_ID") != key:
        raise ValueError("expected matching message ID and two objects")
    radius = quantity(parts[0], "COMMENT HBR", "m")
    if radius <= 0:
        raise ValueError("nonpositive combined radius")
    values = [radius]
    for index, obj in enumerate(parts[1:], 1):
        if obj.get("OBJECT") != f"OBJECT{index}" or obj.get("REF_FRAME") != "EME2000":
            raise ValueError("expected ordered OBJECT1 and OBJECT2 in EME2000")
        values.extend(quantity(obj, a, "km", 1000) for a in axes)
        values.extend(quantity(obj, a + "_DOT", "km/s", 1000) for a in axes)
        values.extend(quantity(obj, field, "m**2") for field in covariance)
    return values


## @brief Read the identity, radius and plane probability cells of the pinned workbook.
# @param data Already hash-verified original XLSX bytes.
# @return Cell text keyed by column letter for worksheet rows 1 through 54, header first.
def cells(data):
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        if len(book.namelist()) != len(set(book.namelist())):
            raise ValueError("duplicate workbook part")
        strings = ElementTree.fromstring(book.read("xl/sharedStrings.xml"))
        shared = ["".join(n.text or "" for n in item.iterfind(".//{*}t"))
                  for item in strings.findall("{*}si")]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    rows = sheet.findall("{*}sheetData/{*}row")
    if [row.get("r") for row in rows] != [str(n) for n in range(1, 55)]:
        raise ValueError("expected worksheet rows 1 through 54 in order")
    table = []
    for n, row in enumerate(rows, 1):
        values = {}
        for cell in row.findall("{*}c"):
            label = cell.get("r", "")
            if not re.fullmatch(r"[AEIJ][0-9]+", label):
                continue
            column = label[0]
            if (label != f"{column}{n}" or column in values or cell.find("{*}f") is not None
                    or len(cell.findall("{*}v")) != 1):
                raise ValueError(f"invalid or duplicate workbook cell {label}")
            text = cell.findtext("{*}v", "")
            if n == 1 or column == "A":
                if cell.get("t") != "s" or not text.isdecimal() or int(text) >= len(shared):
                    raise ValueError(f"invalid string index at {label}")
                text = shared[int(text)]
            elif cell.get("t", "n") != "n":
                raise ValueError(f"expected numeric workbook cell {label}")
            values[column] = text
        if n == 1 and values != dict(A="Conjunction_ID", E="HBR_m", I="Pc2D_NoAdj", J="Pc2D"):
            raise ValueError("wrong workbook identity or probability columns")
        table.append(values)
    return table


## @brief Verify the exact bytes used for decoding and map IDs to worksheet rows.
# @param handoff External handoff root containing the pinned manifest and replay index.
# @param fixtures Directory of external CDMs and the workbook.
# @return Mapping from worksheet row to ID and decoded numeric request.
def requests(handoff, fixtures):
    manifest = compare.reference_bytes(handoff / "experiments/replay/fixtures.sha256",
                                       compare.MANIFEST_SHA256)
    files = {}
    for line in manifest.decode().splitlines():
        digest, name = line.split()
        if name != Path(name).name or name in files or not re.fullmatch("[a-f0-9]{64}", digest):
            raise ValueError("invalid or repeated manifest entry")
        files[name] = digest
    if len(files) != 54 or WORKBOOK not in files:
        raise ValueError("expected 53 CDMs and the workbook")
    compare.reference_bytes(fixtures / WORKBOOK, files.pop(WORKBOOK))
    index = compare.reference_bytes(handoff / "experiments/evidence/replay.csv",
                                    compare.REPLAY_SHA256)
    cases = {}
    for row in csv.DictReader(io.StringIO(index.decode(), newline=""), strict=True):
        if row["target"] == "Pc2D":
            number, key = int(row["sheet_row"]), row["id"]
            if number in cases or key + ".cdm" not in files:
                raise ValueError("unexpected or duplicate worksheet row or ID")
            data = compare.reference_bytes(fixtures / (key + ".cdm"), files.pop(key + ".cdm"))
            try:
                cases[number] = key, decode(key, data)
            except ValueError as exc:
                raise ValueError(f"{key}: {exc}") from exc
    if files or set(cases) != set(range(2, 55)):
        raise ValueError("incomplete worksheet mapping")
    return cases


## @brief Submit the verified batch and validate each worker result by worksheet row.
# @param driver Path to the compiled conjkit candidate executable.
# @param cases Verified cases keyed by sheet row.
# @return Complete ordered CSV records, preserving all typed failures.
def evaluate(driver, cases):
    batch = "".join(f"{n} " + " ".join(map(repr, values)) + "\n"
                    for n, (_, values) in sorted(cases.items()))
    command = [str(driver.resolve()), "native"]
    try:
        response = subprocess.run(command, input=batch, text=True,
                                  capture_output=True, timeout=120, check=True)
    except (OSError, subprocess.SubprocessError) as exc:
        raise DriverFailed(f"{exc} {getattr(exc, 'stderr', '') or ''}") from exc
    lines = response.stdout.splitlines()
    if len(lines) != len(cases):
        raise DriverFailed("incomplete response")
    records = []
    for n, line in zip(sorted(cases), lines):
        tokens = line.split()
        if len(tokens) < 3 or tokens[:2] != [str(n), "native"]:
            raise DriverFailed(f"wrong row or mode at row {n}")
        _, _, status, *numbers = tokens
        if status in ("ok", "rounded_one"):
            names = GEOMETRY + ESTIMATE
        elif status.startswith("pc."):
            names = GEOMETRY
        elif status.startswith("encounter."):
            names = []
        else:
            raise DriverFailed(f"unexpected status at row {n}")
        try:
            if len(numbers) != len(names) or not all(math.isfinite(float(x)) for x in numbers):
                raise ValueError("bad diagnostics")
            if status == "ok" and not 0 < compare.probability(numbers[-1]) < 1:
                raise ValueError("invalid estimate")
            if status == "rounded_one":
                _, _, _, x, y, xx, xy, yy, major, minor, nodes, delta, mass = map(float, numbers)
                if (x or y or xy or xx != yy or xx <= 0 or major != minor or major <= 0 or
                        nodes or delta or mass != 1 or cases[n][1][0] / minor < math.sqrt(74.)):
                    raise ValueError("inconsistent rounded mass")
                status = "ok"
        except (ValueError, InvalidOperation) as exc:
            raise DriverFailed(f"invalid response at row {n}: {exc}") from exc
        key, values = cases[n]
        records.append(dict(sheet_row=n, id=key, target="Pc2D", status=status,
                            radius_m=values[0], **dict(zip(names, numbers))))
    return records


## @brief Run generation with distinct reference, input and driver error statuses.
# @param argv Command-line arguments, defaulting to the invocation of this script.
# @return Zero for success, two for invalid inputs,
# three for missing reference data, or four for worker or algorithm failure.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--handoff", type=Path, required=True, help="external handoff root")
    parser.add_argument("--fixtures", type=Path, required=True, help="PcTestCaseCDMs directory")
    parser.add_argument("--driver", type=Path, required=True, help="conjkit_candidate executable")
    parser.add_argument("--mode", choices=("native",), default="native",
                        help="explicitly select the standard conjkit calculation")
    args = parser.parse_args(argv)
    try:
        cases = requests(args.handoff, args.fixtures)
        records = evaluate(args.driver, cases)
        failed = {r["id"]: r["status"] for r in records if r["status"] != "ok"}
        report = dict(status="driver_failed" if failed else "generated", count=len(records),
                      raw_files_verified=54, failures=failed, cara_commit=compare.CARA_COMMIT,
                      manifest_sha256=compare.MANIFEST_SHA256, replay_sha256=compare.REPLAY_SHA256)
        columns = ["sheet_row", "id", "target", "status", "disk", "radius_m",
                   *GEOMETRY, *ESTIMATE[:-1]]
        writer = csv.DictWriter(sys.stdout, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    except compare.ReferenceUnavailable as exc:
        report = dict(status="reference_unavailable", error=str(exc))
    except DriverFailed as exc:
        report = dict(status="driver_failed", error=str(exc))
    except (OSError, ValueError, KeyError, csv.Error, InvalidOperation) as exc:
        report = dict(status="invalid", error=str(exc))
    report["mode"] = args.mode
    print(json.dumps(report, sort_keys=True), file=sys.stderr)
    return 0 if report["status"] == "generated" else compare.EXIT[report["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
