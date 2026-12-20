#!/usr/bin/env python3
## @file evidence_index.py
# @brief Export the complete 141560e case roster and optionally rehash the recorded local artifacts.
# @author Watson
"""Validate the structure of the evidence ledger independently of the test outcomes."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET


## @brief Split a ledger row without breaking escaped pipes in a shell command.
# @param line One Markdown table row.
# @return Trimmed cell contents with code formatting removed.
def cells(line):
    return [cell.strip().strip('`').replace(r"\|", "|")
            for cell in re.split(r"(?<!\\)\|", line.strip("|"))]


## @brief Check the independent roster, statuses, run keys and all referenced artifact identities.
# @param plan Original checklist with local progress annotations.
# @param ledger Append-only verification document.
# @param roots Optional host evidence roots for checking files without invoking a solver.
# @return Machine-readable results including all preserved failures.
def export(plan, ledger, roots=None):
    required = re.findall(r"^(?:\| |- \[[ x]\] )`([a-z][a-z0-9]*\.[a-z0-9_.]+)`",
                          plan.split("### Completion record template")[0], re.M)
    required = [name for name in required if not name.endswith((".json", ".jsonl"))]
    if len(required) != 58 or len(set(required)) != len(required):
        raise ValueError("missing or duplicate acceptance ID in the plan")
    _, marker, section = ledger.partition("## R13 · Evidence by acceptance case")
    rows, _, register = section.partition("### Run keys and build identity")
    commands, _, files = register.partition("### Artifact register")
    if not marker or not files:
        raise ValueError("missing case or evidence register")
    artifacts = {}
    seen = set()
    blocks = re.findall(r"^```text\n(.*?)^```$", files, re.M | re.S)
    if len(blocks) != 2:
        raise ValueError("missing artifact or build inventory")
    for line in "".join(blocks).splitlines():
        match = re.fullmatch(r"(\S+)\s+([a-f0-9]{64})\s+([WT])/(\S+)", line)
        if not match:
            raise ValueError("invalid artifact record " + line)
        key, digest, root, path = match.groups()
        if (root, path) in seen or Path(path).is_absolute() or ".." in Path(path).parts:
            raise ValueError("invalid or duplicate artifact " + path)
        seen.add((root, path))
        if roots is not None:
            base = roots[root].resolve(strict=True)
            actual = (base / path).resolve(strict=True)
            if not actual.is_relative_to(base) or sha256(actual.read_bytes()).hexdigest() != digest:
                raise ValueError("mismatched artifact " + path)
        artifacts.setdefault(key, []).append(dict(path=root + "/" + path, sha256=digest))
    runs = {}
    for line in commands.splitlines():
        if not line.startswith("| ") or line.startswith("| Key "):
            continue
        key, revision, command, scope = cells(line)
        if key in runs or key not in artifacts or not all((revision, command, scope)):
            raise ValueError("invalid or unverified run key " + key)
        runs[key] = dict(revision=revision, command=command, scope=scope, artifacts=artifacts[key])
    cases = []
    for line in rows.splitlines():
        if not line.startswith("| `"):
            continue
        name, before, expected, actual, keys, status = cells(line)
        evidence = keys.split(", ")
        if (status not in ("PASS", "FAIL", "BLOCKED") or not all((before, expected, actual))
                or any(key not in runs for key in evidence)):
            raise ValueError("incomplete evidence for " + name)
        cases.append(dict(id=name, before=before, expected=expected, observed=actual,
                          runs=evidence, status=status))
    if [case["id"] for case in cases] != required:
        raise ValueError("ledger does not match the planned case order and inventory")
    statuses = Counter(case["status"] for case in cases)
    summary = f'{statuses["PASS"]} PASS and {statuses["FAIL"]} FAIL among the {len(cases)} named cases'
    if summary not in rows or statuses["BLOCKED"]:
        raise ValueError("summary disagrees with the frozen acceptance register")
    return dict(schema="conjkit.evidence-index/v1", files_checked=roots is not None,
                statuses=statuses, cases=cases, runs=runs,
                supporting_files={key: items for key, items in artifacts.items() if key not in runs})


## @brief Verify a clean host run and resolve the exact registered IDs from its JUnit report.
# @param data Bytes of CTest's JUnit file with unabridged passing output.
# @param cases Acceptance records, including cases exercised outside the host run.
# @return Evidence file digest and the CTest name responsible for each host case.
def host_results(data, cases):
    suite = ET.fromstring(data)
    tests = suite.findall("testcase")
    if (not tests or int(suite.get("tests", "-1")) != len(tests)
            or any(int(suite.get(key, "0")) for key in ("failures", "skipped", "disabled", "errors"))):
        raise ValueError("incomplete or unsuccessful host suite")
    wanted = {case["id"] for case in cases if "JT" in case["runs"]}
    found = {}
    for test in tests:
        name = test.attrib["name"]
        if test.get("status") != "run" or any(test.find(k) is not None for k in ("failure", "skipped", "error")):
            raise ValueError("unsuccessful host test " + name)
        ids = [name]
        for line in test.findtext("system-out", "").splitlines():
            if not line.startswith('{"id"') or '"failures"' not in line:
                continue
            row = json.loads(line)
            if row["failures"] != 0 or row.get("checks", 1) <= 0:
                raise ValueError("unsuccessful subcase " + row["id"])
            ids.append(row["id"])
        for group in ids:
            if group in wanted:
                if group in found:
                    raise ValueError("duplicate host case " + group)
                found[group] = name
    if not wanted or wanted != found.keys():
        raise ValueError("missing host cases " + str(sorted(wanted - found.keys())))
    return dict(tests=len(tests), cases=found, sha256=sha256(data).hexdigest())


## @brief Write the case index to stdout. A valid inventory may contain failed comparisons.
def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--check-files", action="store_true", help="rehash the original private evidence")
    args.add_argument("--junit", type=Path, help="verify a host rerun with full CTest output")
    options = args.parse_args()
    root = Path(__file__).resolve().parents[2]
    docs = root / "docs"
    roots = {"W": root / "build/review-141560e.zrmZThHS", "T": root / "build/closure"}
    result = export((docs / "Conjkit_Implementation_Plan_141560e.md").read_text(encoding="utf-8"),
                    (docs / "verification/141560e.md").read_text(encoding="utf-8"),
                    roots if options.check_files else None)
    if options.check_files:
        directory = roots["T"] / "qa"
        evidence = directory / "science"
        matrix = json.loads((evidence / "matrix.json").read_bytes())
        engine = json.loads((evidence / "replay.json").read_bytes())
        cohort = json.loads((evidence / "cohort.json").read_bytes())
        if (not matrix["reproduction"] or matrix["numerical_equivalence"]
                or engine["status"] != "fail" or cohort["failed"] != [45]
                or cohort["unscored"] != [41, 42] or cohort["passed_count"] != 50
                or [case["id"] for case in result["cases"] if case["status"] == "FAIL"]
                != ["parity.runtime", "mc.row45"]):
            raise ValueError("external outcomes disagree with the frozen record")
        result["host"] = host_results((directory / "full.xml").read_bytes(), result["cases"])
    if options.junit:
        result["rerun"] = host_results(options.junit.read_bytes(), result["cases"])
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
