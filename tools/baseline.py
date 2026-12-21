#!/usr/bin/env python3
## @file baseline.py
# @brief Capture the scientific output of the bundled CLI examples and compare two captures.
# @author Watson
"""Run every offline example, keep the raw results, and report each value that differs.

Capture once before a relocation or extraction and once after it, with the same toolchain and
build settings. Numbers are compared as written, so any change in a printed digit is reported.
"""

import argparse
from collections import namedtuple
from decimal import Decimal
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

## @brief Repository root. Examples are passed relative to it so results hold no local paths.
ROOT = Path(__file__).resolve().parents[1]
## @brief Release identity, timing and memory fields, which change from run to run or build to
# build without any change in the science. The fleet summary digest restates all of them.
VOLATILE = frozenset({"build", "compiler", "elapsed_s", "events_per_s", "fleet_summary_sha256",
                      "peak_rss_bytes", "scratch_bytes", "version"})
## @brief Exit statuses meaning the example itself no longer runs: usage, missing input, internal.
BROKEN = frozenset({2, 3, 6})

## @brief One example: file name, argument tokens and whether it publishes a directory.
# @details Tokens may hold {out} for this example's own output directory, {scratch} for the
# parent of all output directories and {cases} for the generated study fixtures.
Case = namedtuple("Case", "name args publishes", defaults=(False,))

## @brief Bundled trajectory pair, catalog and sampling inputs.
SCREEN = "examples/screen"
## @brief Radii and dependence shared by the local probability examples.
PAIR = ("--primary-radius-m", "2", "--secondary-radius-m", "3")
## @brief Two OEMs with covariance and the settings needed for local Pc.
LOCAL = (f"{SCREEN}/A.oem", f"{SCREEN}/B.oem", "--screen-radius-m", "100", *PAIR, "--independent")
## @brief Six revisions of one synthetic encounter.
REVISIONS = tuple(f"examples/encounter_view/demo/cdms/TEST-1A-0{i}.cdm" for i in range(1, 7))

## @brief Every offline example, in the order the guides introduce the commands.
CASES = (
    Case("inspect-oem", ("inspect", f"{SCREEN}/A.oem", "--json")),
    Case("inspect-csv", ("inspect", f"{SCREEN}/A.csv", "--covariance", f"{SCREEN}/A_cov.csv",
                         "--json")),
    Case("inspect-ocm", ("inspect", "examples/tracss/tracks/001.ocm", "--json")),
    Case("closest-csv", ("closest", f"{SCREEN}/A.csv", f"{SCREEN}/B.csv", "--json")),
    Case("closest-oem", ("closest", f"{SCREEN}/A.oem", f"{SCREEN}/B.oem", "--json")),
    Case("screen-csv", ("screen", f"{SCREEN}/A.csv", f"{SCREEN}/B.csv", "--screen-radius-m",
                        "100", "--compute-pc", "never", "--json")),
    Case("screen-oem", ("screen", *LOCAL, "--json")),
    Case("screen-yaml", ("screen", f"{SCREEN}/encounter.yaml", "--json")),
    Case("pc-methods", ("pc", *LOCAL, "--methods", "foster,elrod,disk,principal_circle",
                        "--json")),
    Case("pc-all", ("pc", *LOCAL, "--methods", "all", "--json")),
    Case("pc-auto", ("pc", *LOCAL, "--method", "auto", "--json")),
    Case("pc-ensemble", ("pc", f"{SCREEN}/trials.yaml", "--method", "ensemble", *PAIR, "--json")),
    Case("pc-trajectory-mc", ("pc", f"{SCREEN}/A.csv", f"{SCREEN}/B.csv", "--method",
                              "trajectory_mc", "--factors", f"{SCREEN}/modes.yaml", *PAIR,
                              "--trials", "8192", "--seed", "17", "--json")),
    Case("catalog", ("catalog", f"{SCREEN}/A.csv", "--against", f"{SCREEN}/catalog",
                     "--compute-pc", "never", "--json")),
    Case("compare-trajectories", ("compare-trajectories", f"{SCREEN}/A.csv",
                                  f"{SCREEN}/proposed.csv", "--against", f"{SCREEN}/catalog",
                                  "--screen-radius-m", "100", "--compute-pc", "never", "--json")),
    Case("cdm", ("cdm", "examples/synthetic.cdm", "--independent", "--radius-m", "30", "--json")),
    Case("history", ("history", *REVISIONS, "--independent", "--radius-m", "30", "--json")),
    Case("fleet", ("fleet", "examples/tracss/tracks", "--tracss", "--combined-radius-m", "5",
                   "--independent", "--out", "{out}", "--json"), True),
    Case("benchmark-tracss", ("benchmark", "tracss", "--results", "{scratch}/fleet",
                              "--reference", "examples/tracss/synthetic.csv",
                              "--covariance-units", "m2", "--json")),
    Case("methods", ("methods", "--json")),
    Case("study-plane", ("run", "{cases}/plane.yaml", "--out", "{out}"), True),
    Case("study-transfer", ("run", "{cases}/transfer.yaml", "--out", "{out}"), True),
    Case("study-partial", ("run", "{cases}/partial.yaml", "--out", "{out}"), True),
    Case("study-post", ("run", "{cases}/post.yaml", "--out", "{out}"), True),
)


## @brief Run every example and keep its exit status, standard output and published files.
# @param cli Path of the conjkit executable to record.
# @param out New directory receiving one JSON record per example.
def capture(cli, out):
    out = Path(out)
    out.mkdir(parents=True)
    scratch = Path(tempfile.mkdtemp())
    try:
        cases = scratch / "cases"
        subprocess.run([sys.executable, "-B", str(ROOT / "tests/study/fixtures/build_cases.py"),
                        "--out", str(cases)], check=True, capture_output=True, cwd=ROOT)
        # The executable reports its temporary directory under either spelling on macOS.
        spellings = sorted({str(scratch), str(scratch.resolve())}, key=len, reverse=True)

        ## @brief Replace this run's scratch directory, the only local path in a result.
        # @param text Captured output or file contents.
        # @return Text that is the same for every capture.
        def portable(text):
            for spelling in spellings:
                text = text.replace(spelling, "<scratch>")
            return text

        for case in CASES:
            place = {"out": str(scratch / case.name), "scratch": str(scratch), "cases": str(cases)}
            args = [token.format(**place) for token in case.args]
            run = subprocess.run([str(cli), *args], capture_output=True, text=True, check=False,
                                 cwd=ROOT)
            if run.returncode in BROKEN:
                raise RuntimeError(f"{case.name} no longer runs (exit {run.returncode}): "
                                   f"{run.stderr.strip() or run.stdout.strip()}")
            files = {}
            if case.publishes:
                root = scratch / case.name
                for path in sorted(p for p in root.rglob("*") if p.is_file()):
                    # Checksums restate the other files, including their build identity.
                    if path.name != "checksums.json":
                        files[path.relative_to(root).as_posix()] = portable(
                            path.read_text(encoding="utf-8"))
            record = {"args": [portable(token) for token in args], "exit": run.returncode,
                      "stdout": portable(run.stdout), "files": files}
            (out / f"{case.name}.json").write_text(
                json.dumps(record, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


## @brief Read one result as JSON, as JSON lines or as plain lines, keeping numbers exact.
# @param text Standard output or the contents of one published file.
# @return Parsed value with every number held as the decimal that was written.
def parse(text):
    ## @brief Decode one JSON document without rounding numbers through binary64.
    # @param document Complete JSON text.
    # @return Parsed value.
    def load(document):
        return json.loads(document, parse_float=Decimal, parse_int=Decimal)

    try:
        return load(text)
    except ValueError:
        pass
    lines = [line for line in text.splitlines() if line.strip()]
    try:
        return [load(line) for line in lines]
    except ValueError:
        return lines


## @brief List every leaf that differs, skipping release identity and timing.
# @param where Case name followed by the path walked so far.
# @param before Value from the first capture.
# @param after Value from the second capture.
# @return One line per differing or missing value.
def differences(where, before, after):
    if isinstance(before, dict) and isinstance(after, dict):
        found = []
        for key in sorted(set(before) | set(after)):
            if key in VOLATILE:
                continue
            if key not in before or key not in after:
                side = "second" if key in after else "first"
                found.append(f"{where}.{key}: only in the {side} capture")
            else:
                found += differences(f"{where}.{key}", before[key], after[key])
        return found
    if isinstance(before, list) and isinstance(after, list):
        if len(before) != len(after):
            return [f"{where}: {len(before)} entries -> {len(after)} entries"]
        return [line for i, pair in enumerate(zip(before, after))
                for line in differences(f"{where}[{i}]", *pair)]
    if before != after or type(before) is not type(after):
        return [f"{where}: {before} -> {after}"]
    return []


## @brief Compare two captures example by example.
# @param first Directory written by capture() before a change.
# @param second Directory written by capture() after it.
# @return One line per difference. An empty list means identical scientific output.
def compare(first, second):
    first, second = Path(first), Path(second)
    names = {path.stem for directory in (first, second) for path in directory.glob("*.json")}
    found = []
    for name in sorted(names):
        paths = [directory / f"{name}.json" for directory in (first, second)]
        if not all(path.is_file() for path in paths):
            side = "second" if paths[1].is_file() else "first"
            found.append(f"{name}: only in the {side} capture")
            continue
        before, after = (json.loads(path.read_text(encoding="utf-8")) for path in paths)
        if before["exit"] != after["exit"]:
            found.append(f"{name}: exit {before['exit']} -> {after['exit']}")
        found += differences(f"{name}: stdout", parse(before["stdout"]), parse(after["stdout"]))
        for file in sorted(set(before["files"]) | set(after["files"])):
            if file not in before["files"] or file not in after["files"]:
                side = "second" if file in after["files"] else "first"
                found.append(f"{name}: {file}: only in the {side} capture")
            else:
                found += differences(f"{name}: {file}", parse(before["files"][file]),
                                     parse(after["files"][file]))
    return found


## @brief Capture one executable or compare two captures from the command line.
# @param argv Argument tokens, or None for the process arguments.
# @return Zero for a finished capture or identical captures, one for any difference.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    commands = parser.add_subparsers(dest="command", required=True)
    record = commands.add_parser("capture", help="run every bundled example")
    record.add_argument("--cli", type=Path, required=True, help="conjkit executable")
    record.add_argument("--out", type=Path, required=True, help="new capture directory")
    check = commands.add_parser("compare", help="report every differing value")
    check.add_argument("first", type=Path, help="capture taken before the change")
    check.add_argument("second", type=Path, help="capture taken after the change")
    options = parser.parse_args(argv)
    if options.command == "capture":
        capture(options.cli.resolve(), options.out)
        print(f"Captured {len(CASES)} examples in {options.out}")
        return 0
    found = compare(options.first, options.second)
    for line in found:
        print(line)
    print(f"{len(found)} differences" if found else f"{len(CASES)} examples identical")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
