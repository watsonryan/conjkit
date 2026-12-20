#!/usr/bin/env python3
## @file peak_reference.py
# @brief Diagnose the two distinct density peaks in the row 52 Hall reduction.
# @author Watson
"""Compare native row 52 with unmodified CARA functions under GNU Octave."""
import argparse
from io import BytesIO
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from zipfile import BadZipFile, ZipFile

if __package__:
    from . import capture, compare, generate, native_trace, orbital, plane_inputs
else:
    import capture
    import compare
    import generate
    import native_trace
    import orbital
    import plane_inputs


## @brief Read the worksheet identity, archived counts and CDM from the pinned Git objects.
# @param root External checkout at the revision checked by capture.stage_sources.
# @return Message identifier, original CDM bytes and published reduced and integrated values.
def fixture(root):
    prefix = compare.CARA_COMMIT + ":DataFiles/PcTestCaseCDMs/"
    book = plane_inputs.git_bytes(root, "cat-file", "blob", prefix + generate.WORKBOOK)
    with ZipFile(BytesIO(book)) as archive:
        strings = ["".join(node.itertext()) for node in
                   ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    values = {}
    for cell in sheet.findall(".//{*}c"):
        key = cell.get("r")
        if key in ("A1", "K1", "L1", "A52", "K52", "L52"):
            value = cell.findtext("{*}v")
            values[key] = strings[int(value)] if cell.get("t") == "s" else value
    if [values[k] for k in ("A1", "K1", "L1")] != ["Conjunction_ID", "Nc2D", "Nc3D"]:
        raise ValueError("unexpected workbook columns")
    name = values["A52"]
    if not re.fullmatch("[a-zA-Z0-9_]+", name):
        raise ValueError("unexpected message identifier")
    raw = plane_inputs.git_bytes(root, "cat-file", "blob", prefix + name + ".cdm")
    generate.decode(name, raw)
    return name, raw, float(values["K52"]), float(values["L52"])


## @brief Reintegrate saved independent mesh values using trapezoids and detect rate maxima.
# @param samples Ordered time, flux and optional native underflow flag.
# @return Adjacent step range, positive peaks with brackets, and independent integral.
def mesh(samples):
    intervals = [(b[0]-a[0], a[1]+b[1]) for a, b in zip(samples, samples[1:])]
    if (not intervals or any(t <= 0 for t, _ in intervals) or
            any(x[1] < 0 or not all(map(math.isfinite, x)) for x in samples)):
        raise ValueError("invalid saved flux grid")
    candidates = []
    for i, (t, rate, *_) in enumerate(samples):
        left, right = samples[max(i-1, 0)], samples[min(i+1, len(samples)-1)]
        if rate > 0 and rate >= max(left[1], right[1]) and rate > min(left[1], right[1]):
            candidates.append(dict(time_s=t, rate=rate, bracket_s=[left[0], right[0]]))
    if not candidates:
        raise ValueError("missing positive sampled peak")
    return dict(trapezoids=math.fsum(.5*h*total for h, total in intervals),
                min_step_s=min(intervals)[0], max_step_s=max(intervals)[0], candidates=candidates,
                largest=max(candidates, key=lambda p: p["rate"]))


## @brief Execute the staged reference code with no user startup files or additional paths.
# @param stage Private workspace containing verified source files and a single CDM.
# @return Octave version, reference integral, dynamical bounds and each preliminary search.
def reference(stage):
    script = Path(__file__).with_suffix(".m")
    (stage / script.name).write_bytes(script.read_bytes())
    run = subprocess.run(["octave-cli", "-qf", "--no-history", "--eval", "peak_reference"],
                         cwd=stage, env=dict(os.environ, OCTAVE_PATH="", MATLABPATH=""),
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=600)
    if run.returncode:
        raise ValueError(run.stdout[-2048:].decode(errors="replace"))
    version, integral, *lines = (stage / "reference.txt").read_text().splitlines()
    base = list(map(float, integral.split()))
    value, start, stop, first, last, maximum = base
    if (not all(map(math.isfinite, base)) or not 0 < value <= 1 or
            not start <= first <= maximum <= last <= stop):
        raise ValueError("invalid reference integral or time bounds")
    peaks = []
    budgets = (0, 2, 3, 4, 5)
    if len(lines) != len(budgets):
        raise ValueError("incomplete reference search table")
    for cap, line in zip(budgets, lines):
        label, seed, peak, width, count = map(float, line.split())
        if (label != cap or not all(map(math.isfinite, (seed, peak, width, count)))
                or width <= 0 or not 0 < count <= 1):
            raise ValueError("incomplete reference reduction")
        peaks.append(dict(max_refinements=cap or None, initial_s=seed, peak_s=peak,
                          width_s=width, value=count, in_segment=start <= peak <= stop,
                          in_support=first <= peak <= last))
    samples = []
    for line in (stage / "samples.txt").read_text().splitlines():
        label, *fields = line.split()
        if label == "rate" and len(fields) == 2:
            samples.append(list(map(float, fields)))
        elif label == "search" and len(fields) == 4:
            cap, level = map(int, fields[:2])
            t, q = map(float, fields[2:])
            if not math.isfinite(t) or not math.isfinite(q):
                raise ValueError("invalid search evidence")
            record = peaks[budgets.index(cap)]
            record["refinement_level"] = level
            record.setdefault("search_time_s_q", []).append([t, q])
        else:
            raise ValueError("unknown sample record")
    if any(not row.get("search_time_s_q") for row in peaks):
        raise ValueError("missing search history")
    return dict(octave=version, integrated=value, segment_s=[start, stop], samples=samples,
                support_s=[first, last], rate_peak_s=maximum, reductions=peaks, mesh=mesh(samples))


## @brief Test distinct peak locations, count agreement and automatic escalation.
# @param root Pinned external checkout.
# @param driver Native conjkit_orbital executable.
# @return Structured observations and separate diagnostic checks.
def audit(root, driver):
    with TemporaryDirectory() as temporary:
        stage = Path(temporary)
        capture.stage_sources(root, stage)
        key, raw, published, integrated = fixture(root)
        (stage / "case.cdm").write_bytes(raw)
        process = subprocess.run([str(driver.resolve()), "0", "56"], input=raw, check=True,
                                 stdout=subprocess.PIPE, timeout=120)
        native = orbital.parse(process.stdout.decode(), key, 0)
        detail = native_trace.run(driver, raw, key, "peak")
        reduction, extended, finer = detail["calls"]
        if any(c["status"] != "returned" for c in detail["calls"]):
            raise ValueError("failed diagnostic call")
        for call in (extended, finer):
            history = call["stages"][2]
            history["mesh"] = mesh(history["rates"])
        source = reference(stage)
    reduced, full = native["raw_nc"]
    if reduced is None or full is None:
        raise ValueError("a native Hall calculation failed")
    forced_flips = [cut for cut in orbital.CUTS if (reduced >= cut) != (published >= cut)]
    selected_flips = [cut for cut in orbital.CUTS
                      if (native["adopted"] >= cut) != (integrated >= cut)]
    checks = dict(source_integral=orbital.close(source["integrated"], integrated, orbital.TOL[2]),
                  source_mesh=orbital.close(source["mesh"]["trapezoids"], source["integrated"], 1e-12),
                  forced_only=reduction["attempted"] == ["plane", "reduced"] and
                  reduction["review"] and reduction["pc"] == reduced,
                  extended_only=extended["code"] == 35 and extended["pc"] == full,
                  tighter_integration=orbital.close(finer["pc"], full, 1e-6),
                  independent_sum=orbital.close(finer["stages"][2]["mesh"]["trapezoids"],
                                                full, orbital.TOL[2]),
                  native_integral=orbital.close(full, integrated, orbital.TOL[2]),
                  native_vs_source=orbital.close(full, source["integrated"], orbital.TOL[2]),
                  forced_decisions=forced_flips == [1.e-8, 1.e-7, 1.e-6],
                  selected_decisions=not selected_flips,
                  native_branch=native["method"] == 35 and
                  native["attempted"] == [True, True, True, False],
                  adopted_integral=orbital.family(native["method"]) == 3 and
                  orbital.close(native["adopted"], integrated, orbital.TOL[2]))
    for row in source["reductions"]:
        cap = row["max_refinements"]
        row["native_relative_error"] = abs(reduced / row["value"] - 1.)
        row["workbook_relative_error"] = abs(row["value"] / published - 1.)
        if cap in (2, 3, 4):
            checks[f"cap_{cap}_local"] = row["in_support"] and orbital.close(
                reduced, row["value"], orbital.TOL[1])
        else:
            checks["default_adjacent" if cap is None else "cap_5_adjacent"] = (
                not row["in_segment"] and orbital.close(row["value"], published, orbital.TOL[1]))
    return dict(row=52, key=key, commit=compare.CARA_COMMIT, cdm_sha256=compare.digest(raw),
                workbook=dict(reduced=published, integrated=integrated),
                forced_flips=forced_flips, selected_flips=selected_flips,
                diagnostic_runs=detail, time_origin="CDM TCA",
                forced_comparison=orbital.measure(reduced, published, orbital.TOL[1]),
                selected_comparison=orbital.measure(native["adopted"], integrated, orbital.TOL[2]),
                native=native, reference=source, checks=checks,
                workbook_reduced_match=orbital.close(reduced, published, orbital.TOL[1]),
                relative_tolerance=orbital.TOL[1], peak_check_passed=all(checks.values()))


## @brief Run one opt-in local reference comparison and emit JSON.
# @return Zero for the expected branches, one for disagreement or two for unavailable evidence.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="trusted local checkout of the pinned CARA commit")
    parser.add_argument("driver", type=Path, help="built conjkit_orbital executable")
    args = parser.parse_args()
    try:
        result = audit(args.root, args.driver)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (compare.ReferenceUnavailable, OSError, ValueError, KeyError, IndexError, BadZipFile,
            ElementTree.ParseError, subprocess.SubprocessError) as exc:
        print(exc, file=sys.stderr)
        return 2
    return int(not result["peak_check_passed"])


if __name__ == "__main__":
    raise SystemExit(main())
