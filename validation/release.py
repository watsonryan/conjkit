#!/usr/bin/env python3
## @file release.py
# @brief Check one native Pc2D batch against independent mathematics and measured engine output.
# @author Watson
"""Run the offline 53-case numerical gate. A successful run confers no certification."""

import argparse
import csv
from decimal import Decimal
import io
import json
import math
from pathlib import Path
import re
import struct
import tempfile
from xml.etree import ElementTree
import zipfile

if __package__:
    from . import capture, compare, generate, precision
else:
    import capture
    import compare
    import generate
    import precision


## @brief Canonical staged MATLAB source map at the pinned external revision.
SOURCE_SHA256 = "45e2df4a5eea44a18cae9e93382574325b8dd8569c80be40cf9c0c235f7c0946"
## @brief All original worksheet rows, excluding the header.
ROWS = range(2, 55)
## @brief Original table columns and independent capture operations for integrity checks.
TARGETS = (("Pc2D", "J", "adjustedPlane"), ("Pc2D_NoAdj", "I", "rawPlane"))
## @brief Required source, computation and driver checks for every scope.
BATCH = ("inputs", "native", "driver_identity")
## @brief Independent numerical study using the native calculation alone.
NUMERICS = BATCH + ("native_decimal",)
## @brief A strict run additionally requires independent adjusted MATLAB agreement.
REQUIRED = NUMERICS + ("matlab", "matlab_adjusted")
## @brief Exceptions caused by present but unusable inputs or malformed diagnostics.
INVALID = (ValueError, KeyError, IndexError, TypeError, OSError, csv.Error, zipfile.BadZipFile,
           ElementTree.ParseError, UnicodeError)


## @brief Encode strict canonical JSON for an evidence artifact.
# @param path New destination in this run's private directory.
# @param value Serializable metrics or diagnostic records.
def save(path, value):
    path.write_text(json.dumps(value, sort_keys=True, allow_nan=False, indent=2) + "\n",
                    encoding="utf-8")


## @brief Read the exact shared-string and numeric cells from the pinned workbook subset.
# @param data Already hash-verified original XLSX bytes.
# @param cases Verified worksheet numbers, message IDs and decoded SI vectors.
# @param references Adjusted and raw tables indexed by target and message ID.
# @return Validated row identities and radii for the audit trail.
def workbook(data, cases, references):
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
    records = []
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
        if n == 1:
            if values != dict(A="Conjunction_ID", E="HBR_m", I="Pc2D_NoAdj", J="Pc2D"):
                raise ValueError("wrong workbook identity or probability columns")
            continue
        key, inputs = cases[n]
        if values["A"] != key or float(values["E"]) != inputs[0]:
            raise ValueError(f"workbook ID or hard-body radius mismatch at row {n}")
        for target, column, _ in TARGETS:
            mass = compare.probability(values[column])
            if mass <= 0 or references[target][key] != (n, mass):
                raise ValueError(f"pinned replay differs from workbook {column}{n}")
        records.append(dict(sheet_row=n, id=key, hbr_m=values["E"]))
    return records


## @brief Score exact binary64 native outputs against independent Decimal calculations.
# @param cases Verified original inputs by worksheet row.
# @param records Fresh ordered native results.
# @param reference Adjusted workbook probabilities by verified message ID.
# @return Full precision audit with a separate end-to-end accuracy and threshold decision.
def decimal_score(cases, records, reference):
    audit = precision.audit(cases, records, reference)
    rows = audit["rows"]
    if (audit["count"] != len(ROWS) or len(rows) != len(ROWS) or
            Decimal(audit["relative_tolerance"]) != Decimal(str(compare.RTOL)) or
            precision.projection.PRECISION != 160):
        raise ValueError("incomplete or unexpected Decimal audit policy")
    flips = {f"{cut:.0e}": [] for cut in compare.THRESHOLDS}
    outside = []
    for n, row, candidate in zip(ROWS, rows, records):
        actual = Decimal(row["native"])
        full = Decimal(row["full"])
        error = precision.relative(actual, full)
        if (row["sheet_row"] != n or row["id"] != cases[n][0] or
                Decimal.from_float(float(candidate["disk"])) != actual or
                error != Decimal(row["relative"]["native_to_full"])):
            raise ValueError(f"inconsistent decimal audit at row {n}")
        if error > Decimal(str(compare.RTOL)):
            outside.append(n)
        for cut in compare.THRESHOLDS:
            threshold = Decimal.from_float(cut)
            if (actual >= threshold) != (full >= threshold):
                flips[f"{cut:.0e}"].append(n)
    score = audit["summary"]["native_to_full"]
    if score["within_tolerance"] != len(rows) - len(outside):
        raise ValueError("inconsistent decimal summary")
    if sorted({n for values in flips.values() for n in values}) != audit["math_flip_rows"]:
        raise ValueError("inconsistent threshold crossings in Decimal audit")
    passed = all(audit["summary"][stage]["within_tolerance"] == len(ROWS)
                 for stage in ("integration", "projection", "native_to_full"))
    status = "pass" if passed and not outside and not any(flips.values()) else "fail"
    if audit["math_status"] != status:
        raise ValueError("inconsistent Decimal gate status")
    audit.update(status=status,
                 within_tolerance=score["within_tolerance"], outside_rows=outside, flip_rows=flips,
                 projection_digits=precision.projection.PRECISION)
    return audit


## @brief Disallow ambiguous duplicate metadata keys, including repeated case IDs.
# @param pairs Member names and values returned by the JSON decoder.
# @return Unique member mapping.
def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate capture metadata member")
    return result


## @brief Enumerate the typed fields emitted by the external plane capture script.
# @return Trace keys and their required payload types, independent of C++ geometry.
def plane_schema():
    result = {(mode, "-", "-", "-"): "status" for mode in capture.MODES["plane"]}
    for column in range(1, 26):
        result["decoded", "inputs", "1", str(column)] = "double"
    for block in ("C1", "C2"):
        for row in ("1", "2", "3"):
            for column in ("1", "2", "3"):
                result["decoded", block, row, column] = "double"
    for _, _, mode in TARGETS:
        for field in ("offset_s", "EigL1", "EigL2", "xm", "zm", "sx", "sz", "Pc"):
            result[mode, field, "1", "1"] = "double"
        for field in ("r1", "r2", "xhat", "yhat", "zhat", "Amat"):
            for column in ("1", "2", "3"):
                result[mode, field, "1", column] = "double"
        for field in ("IsPosDef", "IsRemediated", "eigenFallback"):
            result[mode, field, "1", "1"] = "logical"
    return result


## @brief Verify optional Octave dependencies independently of the original source hashes.
# @param sources Staging metadata.
# @param info Runtime report.
# @param engine Requested reference engine.
# @param study Requested call profile.
# @return Verified support details or an empty mapping for a stock engine.
def verify_support(sources, info, engine, study):
    key = "octave_support"
    if key not in sources and key not in info:
        return {}
    support = sources.get(key)
    if ((engine, study) != ("octave", "full") or not isinstance(support, dict)
            or support != info.get(key)):
        raise ValueError("unexpected or inconsistent Octave dependencies")
    modules = support.get("modules")
    if (not isinstance(modules, dict) or set(modules) != set(capture.DATE_MODULES)
            or not all(isinstance(h, str) and re.fullmatch(r"[0-9a-f]{64}", h)
                       for h in modules.values())
            or support != dict(capture.octave_profile(), modules=modules)):
        raise ValueError("incorrect Octave dependency identity")
    return {key: support}


## @brief Verify the complete, ordered inventory and immutable sources for either capture mode.
# @param folder Private engine capture directory.
# @param engine Required runtime identity.
# @param cases Verified original worksheet rows.
# @param study Either plane or full.
# @return Runtime metadata, verified case traces, and plane CSV if present.
def read_capture(folder, engine, cases, study):
    hashes = {}

    ## @brief Verify one provenance artifact and remember the digest of its actual bytes.
    # @param name Filename within the caller-supplied capture.
    # @param expected Optional digest from the case metadata.
    # @return Verified bytes.
    def read(name, expected=None):
        data = compare.reference_bytes(folder / name, expected)
        if not data:
            raise ValueError(f"empty capture artifact {name}")
        hashes[name] = compare.digest(data)
        return data

    info = json.loads(read("capture.json"), object_pairs_hook=unique)
    sources = json.loads(read("sources.json"), object_pairs_hook=unique)
    support = verify_support(sources, info, engine, study)
    runtime = read("runtime.txt").decode().splitlines()
    read("environment.mat")
    script = Path(capture.__file__).with_name("capture_sdk.m")
    staged = sources["source_sha256"]
    encoded = json.dumps(staged, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")
    if (compare.digest(encoded) != SOURCE_SHA256 or info["engine"] != engine or sources["engine"] != engine or
            info["mode"] != study or sources["mode"] != study or
            runtime[:3] != [engine, info["version"], info["platform"]] or
            not info["version"] or not info["platform"] or not staged or
            not isinstance(staged, dict) or info["source_count"] != len(staged) or
            any(not re.fullmatch(r"[0-9a-f]{64}", h) for h in staged.values()) or
            sources["cara_commit"] != compare.CARA_COMMIT or
            sources["manifest_sha256"] != compare.MANIFEST_SHA256 or
            sources["replay_sha256"] != compare.REPLAY_SHA256 or
            sources["driver_sha256"] != compare.digest(script.read_bytes())):
        raise ValueError(f"wrong {engine} capture identity or source pins")
    ids = {key for key, _ in cases.values()}
    if (info["count"] != len(ROWS) or info["raw_files_verified"] != 54 or
            set(info["cases"]) != ids or {p.stem for p in folder.glob("*.tsv")} != ids):
        raise ValueError("capture does not cover the complete verified inventory")
    modes = capture.MODES[study]
    calls = [line.split("\t")[:3] for line in read("calls.txt").decode().splitlines()]
    expected = [[str(n), mode, info["cases"][cases[n][0]]["modes"][mode]]
                for n in ROWS for mode in modes]
    if calls != expected:
        raise capture.CaptureFailed("engine call log contains missing or inconsistent operations")
    failures = {key: case["modes"] for key, case in info["cases"].items()
                if any(state != "returned" for state in case["modes"].values())}
    status = "driver_failed" if failures else "pass"
    if info["driver_failures"] != failures or info["status"] != status:
        raise capture.CaptureFailed("inconsistent engine status")
    data = read("pc.csv") if study == "plane" else None
    traces = {}
    for n in ROWS:
        key = cases[n][0]
        case = info["cases"][key]
        if any(not isinstance(case[k], str) or not re.fullmatch(r"[0-9a-f]{64}", case[k])
               for k in ("mat_sha256", "trace_sha256")):
            raise ValueError(f"missing capture hash at row {n}")
        read(key + ".mat", case["mat_sha256"])
        entries, returned = compare.trace_rows(read(key + ".tsv", case["trace_sha256"]))
        if (case["sheet_row"] != n or tuple(returned) != modes or returned != case["modes"]):
            raise capture.CaptureFailed(f"incomplete or inconsistent engine trace at row {n}")
        traces[n] = entries, returned
    details = dict(status=status, engine=engine, count=len(cases), version=info["version"],
                   platform=info["platform"], source_count=len(staged), source_map_sha256=SOURCE_SHA256,
                   capture_sha256=hashes, **support)
    return details, traces, data


## @brief Verify the stricter release gate for ordinary plane captures.
# @param folder Private MATLAB or optional Octave plane capture directory.
# @param engine Exact required runtime identity.
# @param cases Verified original worksheet rows.
# @return Runtime and digest metadata together with the verified adjusted probabilities.
def verify_capture(folder, engine, cases):
    details, traces, data = read_capture(folder, engine, cases, "plane")
    if details["status"] != "pass":
        raise capture.CaptureFailed("engine reported incomplete or unsuccessful operations")
    ids = {key for key, _ in cases.values()}
    tables = {target: compare.pc_rows(data, ids, selected=target) for target, *_ in TARGETS}
    schema = plane_schema()
    for n in ROWS:
        key, values = cases[n]
        entries, _ = traces[n]
        if {k: entry[0] for k, entry in entries.items()} != schema:
            raise ValueError(f"incomplete or mistyped engine trace at row {n}")
        for column, value in enumerate(values, 1):
            if entries["decoded", "inputs", "1", str(column)][1] != struct.pack(">d", value).hex():
                raise ValueError(f"engine decoded a different input at row {n}, column {column}")
        for kind, token in entries.values():
            if kind == "double" and not math.isfinite(struct.unpack(">d", bytes.fromhex(token))[0]):
                raise ValueError(f"nonfinite engine trace at row {n}")
        for target, _, mode in TARGETS:
            if tables[target][key] != (n, capture.disk(entries, mode)):
                raise ValueError(f"engine CSV and trace differ at row {n}, {mode}")
    return details, tables["Pc2D"]


## @brief Summarize all mandatory evidence without accepting absent or skipped operations.
# @param checks Component results, including typed errors.
# @param names Names that must all be present and successful.
# @return Aggregate gate status with worker and input failures kept distinct.
def outcome(checks, names):
    statuses = [checks.get(name, {}).get("status") for name in names]
    for status in ("driver_failed", "invalid", "reference_unavailable", "fail"):
        if status in statuses:
            return status
    return "pass" if all(status == "pass" for status in statuses) else "invalid"


## @brief A single isolated run. Every artifact is newly generated inside its own directory.
class Gate:
    ## @brief Create output storage without overwriting an earlier study.
    # @param args Validated CLI paths and optional engine source.
    def __init__(self, args):
        ## @brief Input options shared by the verification APIs.
        self.args = args
        args.output.mkdir(parents=True, exist_ok=True)
        ## @brief Unique private evidence directory.
        self.root = Path(tempfile.mkdtemp(prefix="release-", dir=args.output)).resolve()
        ## @brief Immediately available per-stage decisions.
        self.checks = {}
        ## @brief Verified row identity and decoded numerical inputs.
        self.cases = {}
        ## @brief Workbook-checked adjusted and unadjusted reference tables.
        self.references = {}
        ## @brief Fresh native observations shared by all comparisons.
        self.records = []
        ## @brief Adjusted probabilities keyed by their external source.
        self.engine_tables = {}
        ## @brief Exact executable identity before the first worker invocation.
        self.driver_hash = None

    ## @brief Execute an independent step, preserving failures while other checks continue.
    # @param name Unique report component and artifact stem.
    # @param operation Callable returning a complete per-step diagnostic object.
    # @return True on a completed comparison, including a numerical disagreement.
    def step(self, name, operation):
        try:
            details = operation()
            if details["status"] not in compare.EXIT:
                raise ValueError("unknown component result")
        except compare.ReferenceUnavailable as exc:
            details = dict(status="reference_unavailable", error=str(exc))
        except (generate.DriverFailed, capture.CaptureFailed, ArithmeticError) as exc:
            details = dict(status="driver_failed", error=str(exc))
        except INVALID as exc:
            details = dict(status="invalid", error=str(exc))
        save(self.root / f"{name}.json", details)
        self.checks[name] = {k: v for k, v in details.items()
                             if k not in ("cases", "rows", "differences", "capture_sha256", "files")}
        return details["status"] in ("pass", "fail")

    ## @brief Verify original workbook cells, every raw message and both pinned CSV references.
    # @return Fixture provenance and all 53 adjusted and raw target values.
    def inputs(self):
        args = self.args
        self.cases = generate.requests(args.handoff, args.fixtures)
        ids = {key for key, _ in self.cases.values()}
        if set(self.cases) != set(ROWS) or len(ids) != len(ROWS):
            raise ValueError("missing or duplicate worksheet cases")
        replay = compare.reference_bytes(args.handoff / "experiments/evidence/replay.csv",
                                         compare.REPLAY_SHA256)
        for target, *_ in TARGETS:
            self.references[target] = compare.pc_rows(replay, ids, reference=True, selected=target)
        manifest = compare.reference_bytes(args.handoff / "experiments/replay/fixtures.sha256",
                                           compare.MANIFEST_SHA256)
        files = {name: digest for digest, name in (line.split() for line in manifest.decode().splitlines())}
        original = compare.reference_bytes(args.fixtures / generate.WORKBOOK, files[generate.WORKBOOK])
        rows = workbook(original, self.cases, self.references)
        return dict(status="pass", count=len(rows), raw_files_verified=len(files), files=files,
                    workbook_sha256=compare.digest(original), rows=rows)

    ## @brief Compute the adjusted native batch once and retain each typed outcome.
    # @return Batch count, status and digest or a list of failed cases.
    def candidate(self):
        if not self.driver_hash:
            raise generate.DriverFailed("candidate executable unavailable")
        records = generate.evaluate(self.args.driver, self.cases)
        path = self.root / "native.csv"
        columns = ["sheet_row", "id", "target", "status", "disk", "radius_m",
                   *generate.GEOMETRY, *generate.ESTIMATE[:-1]]
        with path.open("x", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
        failures = {r["id"]: r["status"] for r in records if r["status"] != "ok"}
        if failures or len(records) != len(ROWS):
            return dict(status="driver_failed", count=len(records), driver_failures=failures)
        for n, record in zip(ROWS, records):
            key, values = self.cases[n]
            if (record["sheet_row"] != n or record["id"] != key or record["target"] != "Pc2D"
                    or record["radius_m"] != values[0]):
                raise generate.DriverFailed(f"unexpected candidate at row {n}")
        self.records = records
        return dict(status="pass", count=len(records), candidate_sha256=compare.digest(path.read_bytes()))

    ## @brief Apply the direct comparator to the native batch and one verified table.
    # @param reference Adjusted probabilities from the workbook or an independent engine.
    # @return Decision, row errors and threshold changes.
    def score(self, reference):
        native = {row["id"]: (row["sheet_row"], compare.probability(row["disk"]))
                  for row in self.records}
        return dict(target="Pc2D", candidate_sha256=self.checks["native"]["candidate_sha256"],
                    **compare.score_probabilities(reference, native))

    ## @brief Launch MATLAB if requested and validate all evidence from the given engine.
    # @param engine Expected runtime name.
    # @param folder Directory of a trusted external capture or destination of a live one.
    # @return Runtime metadata and the hashes of the verified evidence.
    def engine(self, engine, folder):
        if engine == "matlab" and self.args.cara:
            generated = capture.capture(argparse.Namespace(engine="matlab", mode="plane",
                output=folder, cara=self.args.cara, handoff=self.args.handoff))
            if generated["status"] != "pass":
                raise capture.CaptureFailed("MATLAB did not return every requested operation")
        if folder is None:
            raise compare.ReferenceUnavailable("supply --cara or a trusted MATLAB plane --capture")
        details, self.engine_tables[engine] = verify_capture(folder, engine, self.cases)
        return details

    ## @brief Compare adjusted probabilities only after checking all external evidence.
    # @param name Expected runtime name.
    # @param folder Directory passed to the engine check.
    def compare_engine(self, name, folder):
        if self.step(name, lambda: self.engine(name, folder)) and self.records:
            self.step(name + "_adjusted", lambda: self.score(self.engine_tables[name]))

    ## @brief Check the worker's final bytes against its starting identity.
    # @return Digest and a typed failure if the candidate changed during the run.
    def identity(self):
        if not self.driver_hash or self.driver_hash != compare.digest(self.args.driver.read_bytes()):
            raise generate.DriverFailed("missing or changed candidate executable")
        return dict(status="pass", sha256=self.driver_hash)

    ## @brief Run all available components, never replacing missing evidence with another mode.
    # @return Compact report with links to all detailed JSON and CSV data by content digest.
    def run(self):
        try:
            self.driver_hash = compare.digest(self.args.driver.read_bytes())
        except OSError:
            self.driver_hash = None
        diagnostics = ("native_workbook",)
        if self.args.octave_capture:
            diagnostics += ("octave", "octave_adjusted")
        if self.step("inputs", lambda: self.inputs()):
            if self.step("native", lambda: self.candidate()):
                self.step("native_decimal", lambda: decimal_score(
                    self.cases, self.records, self.references["Pc2D"]))
                self.step("native_workbook", lambda: self.score(self.references["Pc2D"]))
            folder = self.root / "matlab" if self.args.cara else self.args.capture
            self.compare_engine("matlab", folder)
            if self.args.octave_capture:
                self.compare_engine("octave", self.args.octave_capture)
        self.step("driver_identity", lambda: self.identity())
        for name in REQUIRED + diagnostics:
            self.checks.setdefault(name, dict(status="blocked"))
        selected = NUMERICS if self.args.numerics_only else REQUIRED
        numerical_status = outcome(self.checks, NUMERICS)
        native_status = outcome(self.checks, BATCH + ("native_workbook",))
        matlab_status = outcome(self.checks, BATCH + ("matlab", "matlab_adjusted"))
        artifacts = {str(path.relative_to(self.root)): compare.digest(path.read_bytes())
                     for path in sorted(self.root.rglob("*")) if path.is_file()}
        modules = ("release.py", "capture.py", "capture_sdk.m", "compare.py", "generate.py",
                   "moments.py", "projection.py", "precision.py", "plane_inputs.py")
        tools = {name: compare.digest(Path(__file__).with_name(name).read_bytes()) for name in modules}
        result = dict(status=outcome(self.checks, REQUIRED), certified=False, diagnostics=list(diagnostics),
                      numerics=numerical_status, requested_status=outcome(self.checks, selected),
                      scope="numerics" if self.args.numerics_only else "release", required=list(selected),
                      missing=[k for k in REQUIRED if self.checks[k]["status"] in
                               ("reference_unavailable", "blocked")],
                      native_math=numerical_status, native_vs_workbook=native_status, matlab=matlab_status,
                      matlab_source="live" if self.args.cara else "capture" if self.args.capture else "none",
                      directory=str(self.root), checks=self.checks, artifacts=artifacts, tools=tools,
                      cara_commit=compare.CARA_COMMIT, driver_sha256=self.driver_hash,
                      replay_sha256=compare.REPLAY_SHA256, manifest_sha256=compare.MANIFEST_SHA256,
                      relative_tolerance=compare.RTOL, thresholds=compare.THRESHOLDS)
        path = self.root / "report.json"
        save(path, result)
        result["report_sha256"] = compare.digest(path.read_bytes())
        return result


## @brief Run the offline strict gate and print one machine-readable summary.
# @param argv Optional command line arguments without the script name.
# @return Zero for agreement in the requested scope, one for discrepancies, two for invalid data,
# three for unavailable references and four for failed computations.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--numerics-only", action="store_true",
                        help="require native agreement with the independent Decimal calculation only")
    for option in ("handoff", "fixtures", "driver", "output"):
        parser.add_argument("--" + option, type=Path, required=True)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--capture", type=Path, help="existing trusted MATLAB plane capture")
    source.add_argument("--cara", type=Path, help="pinned local CARA checkout for fresh MATLAB calls")
    parser.add_argument("--octave-capture", type=Path, help="also compare native results against Octave for diagnostics")
    args = parser.parse_args(argv)
    if args.numerics_only and (args.cara or args.capture or args.octave_capture):
        parser.error("--numerics-only excludes engine arguments")
    try:
        result = Gate(args).run()
    except INVALID as exc:
        result = dict(status="invalid", requested_status="invalid", numerics="invalid",
                      scope="numerics" if args.numerics_only else "release", certified=False, error=str(exc))
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return compare.EXIT[result["requested_status"]]


if __name__ == "__main__":
    raise SystemExit(main())
