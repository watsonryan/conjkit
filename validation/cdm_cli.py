#!/usr/bin/env python3
## @file cdm_cli.py
# @brief Replay the public CARA messages through the installed CLI and independent Decimal integral.
# @author Watson
"""Write one CSV row per pinned CDM and a separate summary on standard error."""
import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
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
# @return Original CDM paths and bytes in canonical name order.
def messages(folder):
    files = {p: p.read_bytes() for p in sorted(folder.glob("*.cdm"))}
    book = folder / generate.WORKBOOK
    manifest = "".join(f"{hashlib.sha256(v).hexdigest()}  {p.name}\n"
                       for p, v in [*files.items(), (book, book.read_bytes())])
    if len(files) != 53 or hashlib.sha256(manifest.encode()).hexdigest() != compare.MANIFEST_SHA256:
        raise ValueError(f"expected unmodified PcTestCaseCDMs from CARA {compare.CARA_COMMIT}")
    return files


## @brief Compare the local independent-error model and printed provider token separately.
# @param cli Installed executable.
# @param path CDM in the pinned directory.
# @param data Verified source bytes.
# @return One record retaining unavailable cases and numerical failures.
def check(cli, path, data):
    values = generate.decode(path.stem, data)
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
                  within_half_printed_unit=None)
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


## @brief Keep provider differences visible while enforcing independent numerical agreement.
# @return Zero when all eligible estimates pass and exclusions match the speed rule.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    cli = args.cli.resolve()
    rows = [check(cli, p, data) for p, data in messages(args.folder).items()]
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    eligible = [r for r in rows if r["local_pc"] is not None]
    passed = sum(r["within_1e_12"] for r in eligible)
    print(json.dumps(dict(build=subprocess.check_output([cli, "--version"], text=True).strip(),
                          messages=len(rows), eligible=len(eligible), passed=passed,
                          max_relative_error=str(max(r["relative_error"] for r in eligible)),
                          provider_rounding_matches=sum(r["within_half_printed_unit"]
                                                        for r in eligible))), file=sys.stderr)
    return 0 if passed == len(eligible) else 1


if __name__ == "__main__":
    sys.exit(main())
