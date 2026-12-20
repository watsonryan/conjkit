## @file evidence_check.py
# @brief Verify a frozen Appendix A run independently of its summary flags.
# @author Watson
"""Freeze reviewed evidence once and verify it against a separately trusted SHA-256.

Run 'freeze ROOT PHASE MANIFEST' against a completed run and retain its printed
digest independently. Then run 'verify ROOT PHASE MANIFEST --sha256 DIGEST'.
Exit 0 indicates complete agreement on the checked evidence, 1 records open
differences or missing references, and 2 means incomplete or inconsistent data.
The digest binds the observed files. It cannot authenticate their producer.
"""

import argparse
import ast
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import struct
import sys
from decimal import Decimal as D, DecimalException, localcontext
from xml.etree import ElementTree as ET

## @brief Inclusive decision thresholds, independent of the run's reported policy.
CUTS = [1e-8, 1e-7, 1e-6, 1e-4]
## @brief Forced stage tolerances in workbook order.
TOL = [1e-12, 1e-3, 1e-3]
## @brief Four distinct numerical comparisons for every workbook case.
RUNS = ("plane", "reduced", "integrated", "selected")
## @brief Ordered independent Decimal plane method inventory.
METHODS = ("disk", "elrod", "principal_circle", "foster_circle", "principal_square",
           "principal_equal_area", "foster_square", "foster_equal_area")
## @brief Canonical workbook rows, IDs, seeds and reference columns frozen before repair.
ORACLE = "5f58651947a8f450d9bc8f625d01afdc9083624a48b98acda8c645f8ffdc05b4"
## @brief Pinned offline source and input identities.
PINS = dict(cara_commit="4d1d54e69f8c425084c6b9dba0ff76ed9201badd",
            replay_sha256="a14cfcd971297eb2f15ebfba2a15736421e6673f49c6ae23514e582989f432c5",
            manifest_sha256="850e8f783de457a6892220fbf6c3352094883713e8bc7664f73aa0b0da2830e5")
## @brief Required reporting-only tests, including the shared host contracts.
COMMON = "contracts reporting bounded trace source_headers profile_digest".split()
## @brief Original host surface. Extra registered targets are discovered from CTest.
HOST = COMMON + ("encounter pc screen sampling assessment refine fleet elrod diagnostics foster "
                 "scaling methods index rescreen history ephemeris analysis digest manifest audit "
                 "shards rates uncertainty schedule sequence dispersion bfmc credibility "
                 "orbital_sampling hall ephemeris_pc sdmc simulation multistep io io.transport "
                 "io.corpus").split()
## @brief Required installed examples.
EXAMPLES = ("replay encounter_pc replay_study orbital_study orbital_plot rate_study fleet_study "
            "conjunction").split()
## @brief Original counterexamples, distinct from observation-only programs.
PROPOSED = "proxy external flow xml oem split".split()
## @brief Independent release runs required by Appendix A.
RELEASES = ("host/evidence", "strict", "strict-no-capture")
## @brief Input and numerical artifacts from each release gate.
ARTIFACTS = ("inputs.json driver_identity.json native.json native.csv native_decimal.json "
             "native_workbook.json matlab.json").split()


## @brief Reject contract violations even when Python assertions are disabled.
# @param valid Required condition.
# @param message Location or contract that failed.
def require(valid, message):
    if not valid:
        raise ValueError(message)


## @brief Compute a digest on the same immutable bytes that are parsed.
# @param data Original bytes.
# @return Hexadecimal SHA-256.
def digest(data):
    return hashlib.sha256(data).hexdigest()


## @brief Preserve a unique meaning for every JSON field.
# @param pairs Original object entries.
# @return Mapping without duplicate keys.
def unique(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


## @brief Reject nonnumbers and overflow before comparing JSON values.
# @param token JSON numeric spelling.
# @return Finite binary64 value.
def number(token):
    value = float(token)
    require(math.isfinite(value) and (value or not D(token)), "invalid numeric evidence")
    return value


## @brief Decode reports without accepting duplicate fields or nonfinite numeric values.
# @param data Original bytes.
# @return Parsed JSON.
def decode(data):
    return json.loads(data, object_pairs_hook=unique, parse_float=number, parse_constant=number)


## @brief Stable representation for comparison of typed JSON records.
# @param obj JSON-compatible record.
# @return Ordered compact JSON bytes.
def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


## @brief Retrieve the unique release directory without following a path inside a report.
# @param paths Archived relative names.
# @param parent One release run prefix.
# @return Unambiguous path with a trailing slash.
def folder(paths, parent):
    names = {k.rsplit("/", 1)[0] for k in paths if k.startswith(parent + "/release-")
             and k.endswith("/report.json")}
    require(len(names) == 1, "missing or ambiguous release " + parent)
    return names.pop() + "/"


## @brief Read a closed list of Appendix A outputs, including test registrations.
# @param root Archive root without the source checkout.
# @return Mapping from relative paths to the exact report bytes.
def read_run(root):
    names = set(("stress.log flux.txt python.log proposed.xml proposed.log observe.xml observe.log "
                 "probes/CTestTestfile.cmake orbital.json orbital.log orbital.exit thresholds.csv "
                 "numerics.log planes.log host/evidence/planes-synthetic.json "
                 "host/evidence/planes-cdm.json host/conjkit_candidate engine.exit "
                 "matlab-plane.json matlab-full.json strict.exit strict.json "
                 "strict-no-capture.exit strict-no-capture.json").split())
    for mode in ("host", "ubsan", "flight"):
        names.add(mode + ".log")
        names.update(mode + "/" + f for f in ("ctest.xml", "examples.xml", "CMakeCache.txt"))
        names.update(f.relative_to(root).as_posix()
                     for f in (root / mode).rglob("CTestTestfile.cmake"))
    for parent in RELEASES:
        for folder_path in (root / parent).glob("release-*"):
            names.update(f.relative_to(root).as_posix() for f in folder_path.rglob("*") if f.is_file())
        prefix = folder(names, parent)
        names.update(prefix + f for f in ARTIFACTS)
    files = {}
    for name in sorted(names):
        path = root / name
        require(not path.is_symlink() and path.resolve().is_relative_to(root.resolve()),
                "external archive member " + name)
        files[name] = path.read_bytes()
        require(files[name], "empty artifact " + name)
    return files


## @brief Discover all Python test methods from the studied version without executing it.
# @param source Root of the original source export.
# @return Sorted fully qualified test method names.
def python_tests(source):
    tests = []
    for path in sorted((source / "validation").glob("test_*.py")):
        for cls in ast.parse(path.read_bytes()).body:
            if isinstance(cls, ast.ClassDef):
                tests.extend(f"{path.stem}.{cls.name}.{f.name}" for f in cls.body
                             if isinstance(f, ast.FunctionDef) and f.name.startswith("test_"))
    require(len(tests) >= 98 and len(set(tests)) == len(tests), "incomplete Python source inventory")
    return sorted(tests)


## @brief Create a portable content inventory, excluding absolute workspace paths.
# @param files Archive bytes.
# @param phase Explicit baseline or candidate selection.
# @param tests Expected Python identities from the original source.
# @return Versioned manifest.
def manifest(files, phase, tests):
    return dict(schema="conjkit.appendix-a.1", phase=phase, python=tests,
                files={k: digest(v) for k, v in files.items()})


## @brief Authenticate both the manifest and every named archive item before semantic checks.
# @param files Bytes to inspect.
# @param phase Caller-selected phase.
# @param data Exact manifest bytes.
# @param pin SHA-256 supplied independently of the checked files.
# @return Trusted Python method inventory.
def authenticate(files, phase, data, pin):
    require(digest(data) == pin, "untrusted manifest digest")
    saved = decode(data)
    tests = saved["python"]
    require(saved == manifest(files, phase, tests), "stale digest, wrong phase or file inventory")
    return tests


## @brief Validate verbose unittest identities, counts, outcomes and any optional skips.
# @param text Complete verbose log.
# @param expected Identities discovered in the source.
# @return Explicitly named optional dependency skips.
def python_results(text, expected):
    found, skipped = [], []
    pending = None
    for line in text.splitlines():
        match = re.match(r"^(test_\w+) \(([\w.]+)\)", line)
        if match:
            require(not pending, "Python test with no result")
            name, cls = match.groups()
            pending = cls if cls.endswith("." + name) else cls + "." + name
        if pending and " ... " in line:
            outcome = line.rsplit(" ... ", 1)[1]
            if outcome.startswith("skipped ") and pending.endswith(".test_full_mode_octave"):
                skipped.append([pending, outcome])
            else:
                require(outcome == "ok", "Python test failed or skipped " + pending)
            found.append(pending)
            pending = None
    summary = re.findall(r"^Ran (\d+) tests? in ", text, re.M)
    require(not pending and sorted(found) == expected and len(set(found)) == len(found)
            and summary == [str(len(found))] and text.strip().endswith(
                f"OK (skipped={len(skipped)})" if skipped else "OK"), "Python inventory mismatch")
    return skipped


## @brief Read registered CTest identities with no reliance on an observed pass count.
# @param data CMake-generated test registration file.
# @return Test names in registration order.
def registered(data):
    lines = [s for s in data.decode().splitlines() if s.startswith("add_test(")]
    names = []
    for line in lines:
        match = re.match(r'add_test\((?:\[=+\[|")?([\w.-]+)(?:\]=+\]|")?\s', line)
        require(match, "unknown test registration")
        names.append(match[1])
    return names


## @brief Enforce exact identity, status and completeness of a CTest JUnit suite.
# @param data Archived JUnit bytes.
# @param wanted All registered names.
# @param failures Precisely expected baseline failures.
# @return Per-test captured stdout.
def suite(data, wanted, failures=()):
    root = ET.fromstring(data)
    cases = root.findall("testcase")
    require(root.tag == "testsuite" and cases and len(cases) == len(root.findall(".//testcase"))
            and root.get("tests") == str(len(wanted)) and root.get("failures") == str(len(failures))
            and all(root.get(k, "0") == "0" for k in ("skipped", "disabled", "errors"))
            and sorted(c.get("name") for c in cases) == sorted(wanted)
            and len(set(wanted)) == len(wanted), "JUnit inventory or totals")
    result = {}
    for case in cases:
        name = case.get("name")
        failed = name in failures
        require(case.get("status") == ("fail" if failed else "run")
                and case.find("skipped") is None and case.find("error") is None
                and len(case.findall("failure")) == int(failed)
                and (not failed or case.find("failure").get("message") == "Failed"),
                "unexpected JUnit failure or skip " + name)
        result[name] = case.findtext("system-out", "")
    return result


## @brief Compare all host, sanitizer and flight tests to the actual build registrations.
# @param files Frozen archive.
# @param phase Explicit baseline or candidate.
# @return Test and example counts.
def builds(files, phase):
    counts = {}
    for mode in ("host", "ubsan", "flight"):
        flight = mode == "flight"
        cache = files[mode + "/CMakeCache.txt"].decode()
        for flag, enabled in (("FLIGHT", flight), ("VALIDATION", not flight), ("UBSAN", mode == "ubsan")):
            require(f"CONJKIT_{flag}:BOOL={'ON' if enabled else 'OFF'}" in cache.splitlines(),
                    mode + " build flags")
        required = COMMON + ["resources", "flight_dependencies"] if flight else list(HOST)
        if phase == "candidate" and not flight:
            required += ["trajectory", "evidence", "trajectory_consumers",
                         "orbital_shards", "orbital_rescreen", "ground"]
        names = []
        for path, data in files.items():
            if (path.startswith(mode + "/") and path.endswith("CTestTestfile.cmake")
                    and not path.startswith(mode + "/consumer/")):
                names.extend(registered(data))
        require({"conjkit." + k for k in required} <= set(names), mode + " missing required test")
        tests = suite(files[mode + "/ctest.xml"], names)
        require("70 reporting trace records" in tests["conjkit.trace"], "trace inventory")
        if not flight:
            require("53 distinct valid messages in 53 files" in tests["conjkit.io.corpus"], "CDM inventory")
        examples = registered(files[mode + "/consumer/CTestTestfile.cmake"])
        if phase == "candidate" and not flight:
            require("example.ground_replay" in examples, "installed replay missing")
        require({"example." + k for k in (["replay"] if flight else EXAMPLES)} <= set(examples),
                mode + " missing installed example")
        suite(files[mode + "/examples.xml"], examples)
        counts[mode] = [len(names), len(examples)]
        actual = re.findall(r"100% tests passed, 0 tests failed out of (\d+)", files[mode + ".log"].decode())
        require(actual == list(map(str, counts[mode])), mode + " conflicting CTest log")
    return counts


## @brief Verify study cardinality, omission detection, retry and complete pair accounting.
# @param text Stress run stdout.
def stress(text):
    fields = {}
    for key, token in re.findall(r"(\w+)=(\S+)", text):
        if key.endswith("_ms") or key in ("jobs", "reverse"):
            continue
        require(key not in fields, "duplicate stress metric " + key)
        fields[key] = token
    want = dict(objects=4096, pair_slabs=8386560, matched=2048, missed=0, extra=0,
                injected_omissions=1, unresolved=0, faults=0, gaps=0)
    for key, value in want.items():
        require(int(fields[key]) == value, "stress metric " + key)
    require(0 < int(fields["rejected_pairs"]) <= want["pair_slabs"]
            and int(fields["pruned"]) >= 0 and int(fields["tested"]) >= want["matched"]
            and int(fields["pruned"]) + int(fields["tested"]) == want["pair_slabs"]
            and int(fields["outside"]) + int(fields["retained"]) == want["pair_slabs"]
            and int(fields["retained"]) == want["matched"] and number(fields["recall"]) == 1,
            "incomplete stress reconciliation")


## @brief Distinguish the raw zero-hit fraction from retention of an analytical estimate.
# @param text Instrumented one-trial test output.
# @param baseline Whether this run must exhibit the original unsafe decision.
def one_trial(text, baseline):
    row = re.fullmatch(r"plane=(\S+) adopted=(\d+) pc=(\S+) upper95=0\.95 review=(\d)", text.strip())
    require(row and 0 < number(row[1]) < 1, "missing one-trial limits")
    method, value, review = int(row[2]), number(row[3]), int(row[4])
    if baseline:
        require((method, value, review) == (50, 0., 0), "original one-trial failure")
    else:
        require(method in (10, 20, 25, 26, 30, 35, 36) and 0 < value <= 1 and review == 1,
                "insufficient sample precision")


## @brief Check actual values behind the six counterexamples, including nonvacuous grids.
# @param reports Probe stdout by CTest name.
# @param baseline True only for a declared original run.
def probe_values(reports, baseline):
    xml = "3 OBJECT2 -1" if baseline else "-1 OBJECT2 3"
    require("assigned scale: OBJECT1 " + xml + " (" in reports["review.xml"], "XML ownership")
    one_trial(reports["review.external"], baseline)
    proxy = re.findall(r"^R=(\d+) .*pc_present=(\d) pc=(\S+) review=(\d).* auto_sample=(\d)$",
                       reports["review.proxy"], re.M)
    require([r[0] for r in proxy] == ["4", "5", "20"], "proxy cases")
    for radius, present, value, review, sample in proxy:
        if baseline and radius != "4":
            require(present == "1" and 0 <= number(value) < 1e-7 and sample == "0", "baseline proxy")
        else:
            require(sample == "1" and (.99 <= number(value) <= 1 if present == "1" else review == "1"),
                    "unsafe proxy value or skipped automatic sampling")
    flow = re.findall(r"^intervals (\d+), nc (\S+), pc_upper (\S+), unavailable (\d+)$",
                      reports["review.flow"], re.M)
    require([int(r[0]) for r in flow] == [1, 2, 4, 8, 16, 32], "missing flow grid")
    for _, count, upper, gaps in flow:
        require(gaps == "0" and number(upper) == min(1., number(count)), "incomplete flow")
        require((number(count) < .5380618494517481 - 1e-6) if baseline else
                abs(number(count) - .5380618494517481) <= 1e-6, "flow occupancy")
    oem = re.search(r"intervals=(\d+), unavailable=(\d+), cells=(\d+), not-outside=(\d+), "
                    r"unresolved=\d+, tails respected=(\d), crossing retained or unavailable=(\d)",
                    reports["review.oem"])
    require(oem and (oem.groups() == ("1", "0", "26", "0", "0", "0") if baseline else
                     oem.groups()[:2] == ("3", "2") and 0 < int(oem[4]) <= int(oem[3])
                     and oem[5] == oem[6] == "1"), "OEM crossing")
    split = re.findall(r"^Y0=(\d+) m, dv=(\S+) mm/s, d\(2\)=(\S+) m, .*candidate_hits=(\d+), "
                       r"unresolved=(\d+), outside=\d+/2, faults=0, missing=0$",
                       reports["review.split"], re.M)
    require(len(split) == 4 and {(int(y), number(dv)) for y, dv, *_ in split} ==
            {(y, dv) for y in (0, 7000000) for dv in (0., .9765625)}, "split inventory")
    for y, _, distance, hits, unknown in split:
        require(number(distance) == 1000. - 2.**-31 and
                (int(hits) + int(unknown) > 0) == (not baseline or y == "0"), "split contact")


## @brief Check registration, suite labels, successful observations and raw counterexamples.
# @param files Archived outputs.
# @param phase Frozen run designation.
# @return Expected failures verified by numerical value.
def probes(files, phase):
    baseline = phase == "baseline"
    failures = ["review." + k for k in PROPOSED] if baseline else []
    registered_names = registered(files["probes/CTestTestfile.cmake"])
    reports = {}
    for label, keys in (("observe", ["labels", "orbit"]), ("proposed", PROPOSED)):
        wanted = ["review." + k for k in keys]
        failed = failures if label == "proposed" else []
        rows = suite(files[label + ".xml"], wanted, failed)
        log = files[label + ".log"].decode()
        require(f"{len(failed)} tests failed out of {len(wanted)}" in log, label + " probe counts")
        for name, text in rows.items():
            require(text.strip() and all(line in log for line in text.splitlines()), name + " stdout")
        reports.update(rows)
    require(sorted(registered_names) == sorted(reports), "probe registrations")
    probe_values(reports, baseline)
    flux = files["flux.txt"].decode()
    for label, expected in (("Final occupancy minus initial occupancy", .5380618494517482),
                            ("Ballistic flow", .5380618494517481), ("Linear blend", .47973817340840014)):
        rows = re.findall("^" + label + r" (\S+)", flux, re.M)
        require(len(rows) == 1 and abs(number(rows[0]) - expected) <= 1e-12, label)
    return failures


## @brief Bind every comparison to a unique expected case and message identity.
# @param rows Parsed row list.
# @param indices Expected numeric IDs.
# @param index Row-number column.
# @param key Unique string identity column.
# @return Rows in workbook order.
def ordered(rows, indices, index="row", key="key"):
    require(len(rows) == len(indices) and all(type(r[index]) is int and
            isinstance(r[key], str) and r[key] for r in rows)
            and sorted(r[index] for r in rows) == list(indices)
            and len({r[key] for r in rows}) == len(rows), "row inventory " + index)
    return sorted(rows, key=lambda r: r[index])


## @brief Recompute a relative difference at the published precision.
# @param value Measured nonnegative Decimal quantity.
# @param reference Positive reference.
# @return 64-significant-digit relative error.
def relative(value, reference):
    require(value.is_finite() and reference.is_finite() and 0 <= value <= 1
            and 0 < reference <= 1, "invalid Decimal probability")
    with localcontext() as ctx:
        ctx.prec = 64
        return abs(value - reference) / reference


## @brief Verify the 53 by 8 and 128 by 8 independent plane comparisons.
# @param report A decoded plane report.
# @param indices Exact required row numbers.
# @return Validated rows with original identities.
def planes(report, indices):
    rows = ordered(report["rows"], indices)
    require(tuple(report["methods"]) == METHODS and report["tolerance"] == TOL[0]
            and report["total"] == len(rows) and set(report["summary"]) == set(METHODS),
            "plane method inventory or policy")
    worst = [D(0)] * len(METHODS)
    for row in rows:
        require(all(len(row[k]) == len(METHODS) for k in ("actual", "reference", "relative")),
                "incomplete plane vector")
        for i, (x, y, saved) in enumerate(zip(row["actual"], row["reference"], row["relative"])):
            error = relative(D(x), D(y))
            require(error == D(saved) and error <= D("1e-12"), "plane error row " + str(row["row"]))
            worst[i] = max(worst[i], error)
    for i, name in enumerate(METHODS):
        state = report["summary"][name]
        require(state["passed"] == len(rows) and D(state["worst"]) == worst[i], name + " totals")
    return rows


## @brief Compute the bit and magnitude differences of positive binary64 probabilities.
# @param x Native probability.
# @param y Reference probability.
# @return Complete original bit patterns and error metrics.
def metrics(x, y):
    require(type(x) in (int, float) and type(y) in (int, float) and 0 <= x <= 1 and 0 < y <= 1,
            "invalid probability")
    a, b = (struct.pack(">d", z).hex() for z in (x, y))
    ia, ib = int(a, 16), int(b, 16)
    return dict(actual_hex=a, reference_hex=b, absolute_error=abs(x-y), relative_error=abs(x-y)/y,
                ulp_distance=abs(ia-ib), xor_hex=f"{ia^ib:016x}")


## @brief Score the three forced values, workbook-based selection and each inclusive decision.
# @param row Observations for one workbook identity.
# @param detailed Require the candidate's added bit and decision evidence.
# @return Recomputed stage flags, threshold data and signed decision changes.
def score(row, detailed):
    ref, actual = row["reference"], row["actual"]
    stage = 0 if not ref["flags"][0] else 1 if not ref["flags"][1] else 2
    route = {10: 0, 20: 1, 25: 1, 26: 1, 36: 1, 30: 2, 35: 2}[actual["method"]]
    require(len(actual["stages"]) == len(actual["flags"]) == 3 and
            len(actual["raw_nc"]) == 2 and all(type(x) in (int, float) and x >= 0
            and min(1., x) == actual["stages"][i+1] for i, x in enumerate(actual["raw_nc"]))
            and actual["adopted"] == actual["stages"][route] and type(actual["review"]) is bool,
            "inconsistent adoption or raw counts")
    passed = dict(route=route == stage, review=actual["review"] == bool(ref["flags"][stage]))
    changes, csv_rows, numerical, flips = [], [], {}, {}
    for i, name in enumerate(RUNS):
        selected = i == 3
        j = stage if selected else i
        x, y = actual["adopted"] if selected else actual["stages"][i], ref["stages"][j]
        errors = metrics(x, y)
        within = abs(x-y) <= TOL[j]*y
        passed[name] = within and (not selected or passed["route"])
        if not selected:
            flags = actual["flags"][i]
            require(type(flags) in (int, float) and flags >= 0 and int(flags) == flags,
                    "invalid stage flags")
            passed[name + "_violation"] = bool(flags) == bool(ref["flags"][i])
            passed[name + "_bits"] = flags == ref["flags"][i]
        flags = [(x >= cut) != (y >= cut) for cut in CUTS]
        flips[name] = [cut for cut, changed in zip(CUTS, flags) if changed]
        changes.extend((name, row["row"], cut) for cut in flips[name])
        csv_rows.append((row["row"], name, y, x, actual["method"] if selected else "",
                         int(actual["review"]) if selected else "", errors["relative_error"],
                         int(passed[name]), *map(int, flags)))
        numerical[name] = dict(actual=x, reference=y, state="positive" if x else "zero",
                               identical=errors["actual_hex"] == errors["reference_hex"],
                               relative_tolerance=TOL[j], within=within, **errors,
                               cuts=[dict(cut=cut, actual=x >= cut, reference=y >= cut) for cut in CUTS],
                               decisions_match=not any(flags))
    if detailed:
        require(canonical(row["decisions"]) == canonical(dict(flips=flips, numerical=numerical,
                exact_method=None, attempts=None)), "inconsistent stage decisions")
        require(len(actual["attempted"]) == 4 and all(type(v) is bool for v in actual["attempted"])
                and actual["attempted"][route], "invalid stage attempts")
    require(canonical(row["passed"]) == canonical(passed), "inconsistent comparison flags")
    return passed, csv_rows, changes


## @brief Reject missing, duplicated or modified threshold rows and cuts.
# @param data Original threshold CSV.
# @param expected Recomputed typed rows.
def thresholds(data, expected):
    header = ("workbook_row run reference native native_method_tenths review_if_selected "
              "relative_error within_stage_tolerance").split() + [f"flip_at_{t:.0e}" for t in CUTS]
    rows = list(csv.reader(io.StringIO(data.decode()), strict=True))
    require(rows and rows[0] == header and len(rows) == len(expected)+1, "threshold inventory or cuts")
    require(sorted(rows[1:]) == sorted([str(v) for v in row] for row in expected),
            "inconsistent threshold values")


## @brief Check the workbook identity independently and derive all 848 threshold outcomes.
# @param files Frozen archive bytes.
# @param phase Explicit run type.
# @return Original ordered cases, recomputed totals and every decision change.
def orbital(files, phase):
    report = decode(files["orbital.json"])
    require(report["total"] == 53 and report["coordinates"] == "equinoctial"
            and report["confidence"] == .9999 and report["trials"] == 0 and not report["deferred"]
            and report["tolerances"] == TOL and report.get("cuts", [] if phase == "candidate"
            else CUTS) == CUTS, "orbital contract")
    rows = ordered(report["rows"], range(2, 55))
    source = [[r["row"], r["key"], r["seed"], r["reference"]] for r in rows]
    require(digest(canonical(source)) == ORACLE, "modified workbook reference or case binding")
    totals, expected, changes = {}, [], []
    for row in rows:
        status, records, flipped = score(row, phase == "candidate" or "decisions" in row)
        for key, passed in status.items():
            totals[key] = totals.get(key, 0) + passed
        expected.extend(records)
        changes.extend(flipped)
    thresholds(files["thresholds.csv"], expected)
    require(canonical(report["summary"]) == canonical(totals) and
            ast.literal_eval(files["orbital.log"].decode().strip()) == totals, "orbital totals")
    failed = bool(changes or any(v != 53 for v in totals.values()))
    require(files["orbital.exit"].strip() == str(int(failed)).encode(), "orbital exit")
    return rows, totals, changes


## @brief Reconstruct the independent plane gate and its distinct binary64 workbook comparison.
# @param data Verified release files with their directory prefix removed.
# @param cases Pinned, ordered orbital records.
# @param plane_rows Independent Decimal reference and native method vectors.
# @return Recomputed workbook agreement and number of incompatible mathematical intervals.
def native_results(data, cases, plane_rows):
    require(digest(data["inputs.json"]) ==
            "13b18d75511015db19fdcb66761d3dcda13073cf370fe9e4cb0c8d3dc90e4644",
            "wrong fixture identity or radii")
    workbook = decode(data["native_workbook.json"])
    decimal = decode(data["native_decimal.json"])
    native = decode(data["native.json"])
    require(native == dict(candidate_sha256=digest(data["native.csv"]), count=53, status="pass")
            and workbook["candidate_sha256"] == native["candidate_sha256"], "native file identity")
    require(decimal["count"] == 53 and decimal["projection_digits"] == 160
            and decimal["status"] == decimal["math_status"] == "pass"
            and D(decimal["relative_tolerance"]) == D("1e-12")
            and decimal["within_tolerance"] == 53 and decimal["outside_rows"] == []
            and decimal["math_flip_rows"] == [] and decimal["flip_rows"] == {f"{c:.0e}": [] for c in CUTS},
            "independent Decimal policy")
    rows = ordered(decimal["rows"], range(2, 55), "sheet_row", "id")
    table = csv.DictReader(io.StringIO(data["native.csv"].decode()), strict=True)
    require(len(set(table.fieldnames)) == len(table.fieldnames), "ambiguous native CSV")
    records = list(table)
    require(len(records) == 53, "missing native CSV rows")
    outside, incompatible, differences, series = [], [], [], {}
    flips = {f"{c:.0e}": [] for c in CUTS}
    for obs, row, plane, case in zip(records, rows, plane_rows, cases):
        n = case["row"]
        x, y = case["actual"]["stages"][0], case["reference"]["stages"][0]
        require(obs["id"] == row["id"] == plane["key"] == case["key"] and obs["target"] == "Pc2D"
                and obs["status"] == "ok" and obs["sheet_row"] == str(n) and number(obs["disk"]) == x
                and None not in obs and None not in obs.values(), f"native row {n}")
        a, b, full, rounded = (D(row[k]) for k in ("native", "workbook", "full", "rounded_plane"))
        require(a == D.from_float(x) == D(plane["actual"][0]) and b == D.from_float(y)
                and full == D(plane["reference"][0]) and all((a >= D.from_float(t)) ==
                (full >= D.from_float(t)) for t in CUTS), f"cross-report row {n}")
        values = dict(integration=relative(a, rounded), projection=relative(rounded, full),
                      native_to_full=relative(a, full), full_to_workbook=relative(full, b),
                      native_to_workbook=relative(a, b))
        require({k: D(v) for k, v in row["relative"].items()} == values, f"Decimal metrics {n}")
        for key, error in values.items():
            series.setdefault(key, []).append((error, n))
        with localcontext() as ctx:
            ctx.prec = 200
            if min(full, b) * (1 + D("1e-12")) < max(full, b) * (1 - D("1e-12")):
                incompatible.append(n)
        m = metrics(x, y)
        m["candidate_hex"] = m.pop("actual_hex")
        if m["relative_error"] > TOL[0]:
            outside.append(n)
        if m["candidate_hex"] != m["reference_hex"]:
            differences.append(dict(sheet_row=n, id=case["key"], disk=x, reference=y, **m))
        for cut in CUTS:
            if (x >= cut) != (y >= cut):
                flips[f"{cut:.0e}"].append(n)
    require(decimal["incompatible_rows"] == incompatible and set(decimal["summary"]) == set(series),
            "incompatible workbook cases")
    for stage, points in series.items():
        count = sum(p[0] <= D("1e-12") for p in points)
        worst, n = max(points, key=lambda p: p[0])
        saved = decimal["summary"][stage]
        require(saved["within_tolerance"] == count and D(saved["worst_relative"]) == worst
                and saved["worst_sheet_row"] == n and (stage.endswith("workbook") or count == 53),
                "Decimal summary " + stage)
    status = "fail" if outside or any(flips.values()) else "pass"
    require(workbook["count"] == 53 and workbook["status"] == status and workbook["target"] == "Pc2D"
            and workbook["relative_tolerance"] == TOL[0] and workbook["outside_rows"] == outside
            and workbook["outside_tolerance"] == len(outside) and workbook["within_tolerance"] == 53-len(outside)
            and workbook["identical"] == 53-len(differences) and workbook["flip_rows"] == flips
            and canonical(workbook["differences"]) == canonical(differences), "workbook diagnostics")
    return dict(status=status, within=53-len(outside), identical=53-len(differences),
                incompatible=len(incompatible))


## @brief Check every saved artifact against its report, command output and actual driver.
# @param files Archived bytes.
# @param parent Release run prefix.
# @param cases Verified orbital cases.
# @param plane_rows Verified independent plane comparisons.
# @return Recomputed workbook agreement and MATLAB status.
def release(files, parent, cases, plane_rows):
    prefix = folder(files, parent)
    data = {k[len(prefix):]: v for k, v in files.items() if k.startswith(prefix)}
    report_bytes = data.pop("report.json")
    report = decode(report_bytes)
    numerics = parent == "host/evidence"
    if numerics:
        records = [s for s in files["numerics.log"].splitlines() if s.startswith(b"{")]
        require(len(records) == 1, "numerical gate stdout")
        stdout = decode(records[0])
    else:
        stdout = decode(files[parent + ".json"])
    require(stdout.pop("report_sha256") == digest(report_bytes) and canonical(stdout) == canonical(report)
            and report["artifacts"] == {k: digest(v) for k, v in data.items()},
            parent + " release artifact digest")
    require(all(report[key] == value for key, value in PINS.items())
            and report["scope"] == ("numerics" if numerics else "release")
            and report["thresholds"] == CUTS and report["relative_tolerance"] == TOL[0]
            and report["certified"] is False and report["native_math"] == report["numerics"] == "pass"
            and report["matlab_source"] == ("capture" if parent == "strict" else "none")
            and report["driver_sha256"] == digest(files["host/conjkit_candidate"]),
            parent + " release policy or binary")
    checks = report["checks"]
    required = ["inputs", "native", "driver_identity", "native_decimal"]
    require(report["required"] == (required if numerics else required+["matlab", "matlab_adjusted"])
            and all(checks[k]["status"] == "pass" for k in required)
            and checks["driver_identity"]["sha256"] == report["driver_sha256"], "release checks")
    for name in data:
        if name.endswith(".json"):
            item = decode(data[name])
            compact = {k: v for k, v in item.items() if k not in
                       ("cases", "rows", "differences", "capture_sha256", "files")}
            require(canonical(checks[name[:-5]]) == canonical(compact), "stale release step " + name)
    agreement = native_results(data, cases, plane_rows)
    require(report["native_vs_workbook"] == agreement["status"], "hidden workbook disagreement")
    status = report["matlab"]
    require(report["status"] == status and report["requested_status"] == ("pass" if numerics else status),
            "release outcome")
    if status == "reference_unavailable":
        require(report["missing"] == ["matlab", "matlab_adjusted"]
                and checks["matlab"]["status"] == status and checks["matlab_adjusted"]["status"] == "blocked",
                "missing MATLAB evidence")
    else:
        require(parent == "strict" and status in ("pass", "fail") and not report["missing"]
                and checks["matlab"]["status"] == "pass" and checks["matlab_adjusted"]["status"] == status
                and checks["matlab_adjusted"]["count"] == 53, "MATLAB disposition")
    if not numerics:
        expected = {"pass": b"0", "fail": b"1", "reference_unavailable": b"3"}[status]
        require(files[parent + ".exit"].strip() == expected, parent + " exit")
    return agreement, status


## @brief Validate the complete Appendix A inventory and preserve every open difference.
# @param files Authenticated file bytes.
# @param phase Explicit run designation.
# @param tests Trusted Python source inventory.
# @return An integrity result separate from comparison or release approval.
def inspect(files, phase, tests):
    inventory = builds(files, phase)
    skips = python_results(files["python.log"].decode(), tests)
    stress(files["stress.log"].decode())
    failures = probes(files, phase)
    cases, totals, changes = orbital(files, phase)
    cdm = planes(decode(files["host/evidence/planes-cdm.json"]), range(2, 55))
    synthetic = planes(decode(files["host/evidence/planes-synthetic.json"]), range(128))
    require(all(row["key"] == f"synthetic-{i}" for i, row in enumerate(synthetic)), "synthetic IDs")
    reports = [release(files, parent, cases, cdm) for parent in RELEASES]
    workbook, matlab = reports[1]
    require(all(v[0] == workbook for v in reports), "inconsistent release runs")
    engines = {mode: decode(files["matlab-" + mode + ".json"])["status"] for mode in ("plane", "full")}
    require(all(s in ("pass", "reference_unavailable") for s in engines.values())
            and files["engine.exit"].strip() == (b"0" if engines["full"] == "pass" else b"3")
            and (engines["plane"] == "pass") == (matlab in ("pass", "fail")), "engine status")
    open_items = [reason for reason, condition in (
        ("baseline_failures", failures), ("python_skips", skips),
        ("orbital_disagreement", any(n != 53 for n in totals.values())),
        ("threshold_changes", changes), ("workbook_disagreement", workbook["status"] != "pass"),
        ("matlab_unverified", matlab != "pass" or engines["full"] != "pass")) if condition]
    return dict(phase=phase, integrity="verified", comparisons="open" if open_items else "agree",
                open_items=open_items, files=len(files), builds=inventory, python=len(tests),
                skips=skips, proposed_failures=failures, observations=2, stress_pairs=8386560,
                plane_values=len(METHODS)*(len(cdm)+len(synthetic)), orbital=totals,
                cuts=len(cases)*len(RUNS)*len(CUTS), flips=changes, workbook=workbook,
                matlab=engines, certified=False)


## @brief Freeze validated evidence once or check it against a separately maintained digest.
# @param argv Optional command line arguments.
# @return Zero on agreement or successful freeze, one on open comparisons, two on invalid input.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    commands = parser.add_subparsers(dest="operation", required=True)
    for name in ("freeze", "verify"):
        command = commands.add_parser(name, allow_abbrev=False)
        command.add_argument("root", type=Path, help="Appendix A RUN directory")
        command.add_argument("phase", choices=("baseline", "candidate"))
        command.add_argument("manifest", type=Path)
        if name == "freeze":
            command.add_argument("--source", type=Path, help="source export (default ROOT/../src)")
        else:
            command.add_argument("--sha256", required=True, help="trusted manifest SHA-256")
    args = parser.parse_args(argv)
    try:
        files = read_run(args.root)
        if args.operation == "freeze":
            tests = python_tests(args.source or args.root.parent / "src")
            inspect(files, args.phase, tests)
            data = canonical(manifest(files, args.phase, tests)) + b"\n"
            with args.manifest.open("xb") as output:
                output.write(data)
            print(digest(data))
            return 0
        tests = authenticate(files, args.phase, args.manifest.read_bytes(), args.sha256)
        result = inspect(files, args.phase, tests)
        print(json.dumps(result, sort_keys=True, allow_nan=False))
        return int(bool(result["open_items"]))
    except (OSError, ValueError, KeyError, TypeError, IndexError, AttributeError, SyntaxError,
            OverflowError, DecimalException, ET.ParseError, csv.Error) as exc:
        print(json.dumps(dict(integrity="invalid", error=str(exc))), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
