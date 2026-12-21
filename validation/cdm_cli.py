#!/usr/bin/env python3
## @file cdm_cli.py
# @brief Replay the public CARA messages through the installed CLI, an independent Decimal integral
#        and the published workbook.
# @author Watson
"""Write one CSV row per pinned CDM and a separate summary on standard error.

Each estimate is compared twice. The independent Decimal integral checks its accuracy at a
relative tolerance of 1e-12. The published workbook checks agreement with CARA at the tolerance
of CARA's own plane integral, and reports how many rows also reproduce at 1e-12.
"""
import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys

if __package__:
    from . import compare, generate, moments, precision, projection
else:
    import compare
    import generate
    import moments
    import precision
    import projection


## @brief Verify the public fixture bytes directly, without an external replay index.
# @param folder PcTestCaseCDMs directory from the pinned CARA release.
# @return Original CDM paths and bytes in canonical name order, then the workbook bytes.
def messages(folder):
    files = {p: p.read_bytes() for p in sorted(folder.glob("*.cdm"))}
    book = folder / generate.WORKBOOK
    table = book.read_bytes()
    manifest = "".join(f"{hashlib.sha256(v).hexdigest()}  {p.name}\n"
                       for p, v in [*files.items(), (book, table)])
    if len(files) != 53 or hashlib.sha256(manifest.encode()).hexdigest() != compare.MANIFEST_SHA256:
        raise ValueError(f"expected unmodified PcTestCaseCDMs from CARA {compare.CARA_COMMIT}")
    return files, table


## @brief Read the published adjusted plane probabilities from the verified workbook.
# @param data Workbook bytes already checked against the manifest.
# @param ids Message identifiers of the verified CDMs.
# @return Worksheet row, combined radius and Pc2D keyed by message ID.
def published(data, ids):
    table = {}
    for n, values in enumerate(generate.cells(data)[1:], 2):
        try:
            table[values["A"]] = n, float(values["E"]), compare.probability(values["J"])
        except KeyError as missing:
            raise ValueError(f"incomplete workbook row {n}") from missing
        if table[values["A"]][2] <= 0:
            raise ValueError(f"expected a positive probability in workbook row {n}")
    if table.keys() != set(ids):
        raise ValueError("workbook rows do not match the messages")
    return table


## @brief Compare one local estimate with the published workbook value.
# @param actual Local probability, or None for an excluded encounter.
# @param expected Published adjusted plane probability.
# @return Relative difference and the outcome at both tolerances, all None when excluded.
def against_workbook(actual, expected):
    if actual is None:
        return dict(workbook_relative_difference=None, workbook_within_1e_12=None,
                    workbook_agrees=None)
    difference = abs(actual - expected) / expected
    return dict(workbook_relative_difference=difference,
                workbook_within_1e_12=difference <= compare.RTOL,
                workbook_agrees=compare.agrees(expected, actual))


## @brief Summarize agreement with the workbook over the eligible rows.
# @param rows Records returned by check().
# @return Counts at both tolerances, the largest and median differences and changed decisions.
def workbook_summary(rows):
    eligible = [r for r in rows if r["local_pc"] is not None]
    worst = max(eligible, key=lambda r: r["workbook_relative_difference"])
    changed = compare.flips((r["sheet_row"], r["workbook_pc"], r["local_pc"]) for r in eligible)
    return dict(compared=len(eligible), relative_tolerance=compare.AGREEMENT_RTOL,
                absolute_tolerance=compare.AGREEMENT_ATOL,
                agree=sum(r["workbook_agrees"] for r in eligible),
                within_1e_12=sum(r["workbook_within_1e_12"] for r in eligible),
                max_relative_difference=worst["workbook_relative_difference"],
                max_sheet_row=worst["sheet_row"],
                median_relative_difference=statistics.median(
                    r["workbook_relative_difference"] for r in eligible),
                decision_flips=sum(map(len, changed.values())))


## @brief Compare the local estimate with the independent integral, the workbook and the token.
# @param cli Installed executable.
# @param path CDM in the pinned directory.
# @param data Verified source bytes.
# @param reference Worksheet row, combined radius and Pc2D published for this message.
# @return One record retaining unavailable cases and numerical failures.
def check(cli, path, data, reference):
    values = generate.decode(path.stem, data)
    sheet_row, radius, expected = reference
    if radius != values[0]:
        raise ValueError(f"{path.name} workbook radius mismatch")
    speed = math.dist(values[4:7], values[16:19])
    call = subprocess.run([cli, "cdm", path, "--independent", "--json"], text=True,
                          capture_output=True, timeout=30)
    if call.returncode not in (0, 4):
        raise RuntimeError(f"{path.name} {call.stderr}")
    row, = json.loads(call.stdout)["rows"]
    if (row["message_id"] != path.stem or row["source_sha256"] != hashlib.sha256(data).hexdigest()
            or row["radius_m"] != values[0] or row["provider_hbr_m"] != values[0]):
        raise ValueError(f"{path.name} identity or radius mismatch")
    actual = row["local_pc"]
    token = row["provider_pc_token"]
    result = dict(message_id=path.stem, sha256=row["source_sha256"], tca_utc=row["tca_utc"],
                  speed_mps=speed, combined_radius_m=values[0], status=row["status"],
                  local_pc=actual, independent_pc=None, relative_error=None, within_1e_12=None,
                  provider_method=row["provider_method"], provider_token=token,
                  within_half_printed_unit=None, sheet_row=sheet_row, workbook_pc=expected,
                  **against_workbook(actual, expected))
    if speed < 1:
        if actual is not None or row["status"] != "encounter.slow_encounter" or call.returncode != 4:
            raise ValueError(f"{path.name} expected slow encounter exclusion")
        return result
    if actual is None or row["status"] != "estimated" or call.returncode:
        raise ValueError(f"{path.name} missing eligible estimate")
    reference = moments.disk(*projection.project(values))
    estimate = Decimal.from_float(actual)
    error = precision.relative(estimate, reference)
    with localcontext() as ctx:
        ctx.prec = 80
        printed = Decimal(token)
        unit = Decimal(1).scaleb(printed.as_tuple().exponent)
        result.update(independent_pc=reference, relative_error=error,
                      within_1e_12=error <= Decimal("1e-12"),
                      within_half_printed_unit=abs(estimate - printed) <= unit / 2)
    return result


## @brief Keep provider differences visible while enforcing both numerical comparisons.
# @return Zero when all eligible estimates pass the independent check, agree with the workbook
#         and keep its threshold decisions, and exclusions match the speed rule.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    cli = args.cli.resolve()
    files, table = messages(args.folder)
    references = published(table, {p.stem for p in files})
    rows = [check(cli, p, data, references[p.stem]) for p, data in files.items()]
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    eligible = [r for r in rows if r["local_pc"] is not None]
    passed = sum(r["within_1e_12"] for r in eligible)
    book = workbook_summary(rows)
    print(json.dumps(dict(build=subprocess.check_output([cli, "--version"], text=True).strip(),
                          messages=len(rows), eligible=len(eligible), passed=passed,
                          max_relative_error=str(max(r["relative_error"] for r in eligible)),
                          provider_rounding_matches=sum(r["within_half_printed_unit"]
                                                        for r in eligible),
                          workbook=book)), file=sys.stderr)
    agreed = book["agree"] == book["compared"] and not book["decision_flips"]
    return 0 if passed == len(eligible) and agreed else 1


if __name__ == "__main__":
    sys.exit(main())
