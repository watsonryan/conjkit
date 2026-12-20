## @file test_release.py
# @brief Exercise a complete synthetic release study and corrupt each source independently.
# @author Watson
"""No external data, engine or compiler is required for these isolated gate tests."""

import contextlib
import csv
from decimal import Decimal
import io
import json
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch
import zipfile

if __package__:
    from . import capture, compare, generate, precision, release
else:
    import capture
    import compare
    import generate
    import precision
    import release


## @brief Construct the workbook subset consumed by the original fixture decoder.
# @param corrupt Optional XML replacement for the first row's adjusted cell.
# @return Minimal synthetic ZIP bytes with 53 independent message identities.
def workbook(corrupt=None):
    words = ["Conjunction_ID", "HBR_m", "Pc2D_NoAdj", "Pc2D"]
    words += [f"case{n}" for n in range(2, 55)]
    strings = "<sst>" + "".join(f"<si><t>{s}</t></si>" for s in words) + "</sst>"
    rows = ['<row r="1">' + "".join(f'<c r="{k}1" t="s"><v>{i}</v></c>'
                                    for i, k in enumerate("AEIJ")) + "</row>"]
    for n in range(2, 55):
        adjusted = f'<c r="J{n}"><v>.5</v></c>' if n != 2 or corrupt is None else corrupt
        rows.append(f'<row r="{n}"><c r="A{n}" t="s"><v>{n+2}</v></c>'
                    f'<c r="E{n}"><v>10</v></c><c r="I{n}"><v>.25</v></c>{adjusted}</row>')
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w") as book:
        book.writestr("xl/sharedStrings.xml", strings)
        book.writestr("xl/worksheets/sheet1.xml",
                      "<worksheet><sheetData>" + "".join(rows) + "</sheetData></worksheet>")
    return data.getvalue()


## @brief Generate exact scalar traces for one independently captured operation.
# @param mode Name of the declared operation.
# @param mass Disk probability for this call.
# @return Operation declaration and its typed scalar rows.
def operation(mode, mass):
    rows = [f"{mode}\treturned\t-\t-\t-\t-\t-"]
    if mode == "decoded":
        fields = {"inputs": (1, 25), "C1": (3, 3), "C2": (3, 3)}
    else:
        fields = dict.fromkeys(("offset_s", "EigL1", "EigL2", "xm", "zm", "sx", "sz",
                               "IsPosDef", "IsRemediated", "eigenFallback", "Pc"), (1, 1))
        fields.update(dict.fromkeys(("r1", "r2", "xhat", "yhat", "zhat", "Amat"), (1, 3)))
    for name, (nr, nc) in fields.items():
        for row in range(1, nr+1):
            for col in range(1, nc+1):
                token = "double\t" + struct.pack(">d", mass if name == "Pc" else 1.).hex()
                if name == "inputs" and col == 1:
                    token = "double\t" + struct.pack(">d", 10.).hex()
                if name in ("IsPosDef", "IsRemediated", "eigenFallback"):
                    token = "logical\t" + str(int(name == "IsPosDef"))
                rows.append(f"{mode}\treturned\t{name}\t{row}\t{col}\t{token}")
    return rows


## @brief Test isolated source pins, fresh worker calls and the full failure matrix.
class Release(unittest.TestCase):
    ## @brief Prepare synthetic files with independent, test-local immutable digest expectations.
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        ## @brief Isolated study inputs and outputs.
        self.root = Path(temp.name)
        ## @brief Location of the synthetic capture.
        self.engine = self.root / "engine"
        ## @brief Placeholder worker identity.
        self.driver = self.root / "candidate"
        self.driver.write_bytes(b"worker")
        ## @brief Fabricated messages with a stubbed successful decoder.
        self.data = self.root / "data"
        self.data.mkdir()
        ## @brief Workbook path with the original expected name.
        self.book = self.data / generate.WORKBOOK
        self.book.write_bytes(workbook())
        ## @brief Complete frozen replay table in a temporary handoff tree.
        self.archive = self.root / "experiments/evidence/replay.csv"
        self.archive.parent.mkdir(parents=True)
        with self.archive.open("w", newline="") as output:
            writer = csv.writer(output)
            writer.writerow(["sheet_row", "id", "target", "reference", "disk"])
            for n in range(2, 55):
                (self.data / f"case{n}.cdm").write_bytes(str(n).encode())
                writer.writerow([n, f"case{n}", "Pc2D", .5, "never read"])
                writer.writerow([n, f"case{n}", "Pc2D_NoAdj", .25, "never read"])
        ## @brief Sole worker output for controlled discrepancy injection.
        self.mass = .5
        fake = json.dumps({"synthetic.m": compare.digest(b"fake")}, separators=(",", ":")).encode()
        for stub in (patch.object(release, "SOURCE_SHA256", compare.digest(fake)),
                     patch.object(generate, "decode", return_value=[10.] + [1.]*24),
                     patch.object(generate, "evaluate", side_effect=self.evaluate),
                     patch.object(precision.projection, "project", return_value=[Decimal(1)]*6),
                     patch.object(precision.moments, "disk", return_value=Decimal(".5"))):
            stub.start()
            self.addCleanup(stub.stop)
        self.pin()

    ## @brief Pin all test-only source hashes after creating or intentionally altering the data.
    def pin(self):
        manifest = self.root / "experiments/replay/fixtures.sha256"
        manifest.parent.mkdir(parents=True, exist_ok=True)
        manifest.write_text("".join(f"{compare.digest(f.read_bytes())}  {f.name}\n"
                                    for f in self.data.iterdir()))
        stub = patch.multiple(compare, MANIFEST_SHA256=compare.digest(manifest.read_bytes()),
                              REPLAY_SHA256=compare.digest(self.archive.read_bytes()))
        stub.start()
        self.addCleanup(stub.stop)

    ## @brief Simulate one fresh batch. Any request for another calculation is invalid.
    # @param driver Executable identity for the synthetic batch.
    # @param cases Checked case map.
    # @return Fresh synthetic estimates in worksheet order.
    def evaluate(self, driver, cases):
        self.assertEqual(driver, self.driver)
        records = []
        for n, (key, values) in sorted(cases.items()):
            row = dict.fromkeys(generate.GEOMETRY + generate.ESTIMATE, "1")
            row.update(sheet_row=n, id=key, target="Pc2D", radius_m=values[0],
                       disk=repr(self.mass), status="ok" if self.mass else "pc.failure")
            records.append(row)
        return records

    ## @brief Assemble test-only synthetic capture evidence matching the independent file schema.
    # @param adjusted Adjusted reference from the synthetic external engine.
    # @param engine Runtime recorded by the external process.
    def capture(self, adjusted=.5, engine="matlab"):
        self.engine.mkdir()
        rows = {n: f"case{n}" for n in range(2, 55)}
        lines = ["mode\tstatus\tfield\trow\tcolumn\ttype\tvalue"]
        for mode, value in zip(capture.MODES["plane"], (0, .25, adjusted)):
            lines += operation(mode, value)
        for key in rows.values():
            (self.engine / (key + ".mat")).write_bytes(b"synthetic MAT")
            (self.engine / (key + ".tsv")).write_text("\n".join(lines) + "\n")
        report = capture.collect(self.engine, rows, "plane")
        report.update(engine=engine, mode="plane", version="synthetic", platform="test",
                      source_count=1, raw_files_verified=54)
        script = Path(capture.__file__).with_name("capture_sdk.m")
        sources = dict(engine=engine, mode="plane", cara_commit=compare.CARA_COMMIT,
                       manifest_sha256=compare.MANIFEST_SHA256, replay_sha256=compare.REPLAY_SHA256,
                       source_sha256={"synthetic.m": compare.digest(b"fake")},
                       driver_sha256=compare.digest(script.read_bytes()))
        (self.engine / "capture.json").write_text(json.dumps(report))
        (self.engine / "sources.json").write_text(json.dumps(sources))
        (self.engine / "runtime.txt").write_text(f"{engine}\nsynthetic\ntest\nBLAS\n")
        (self.engine / "environment.mat").write_bytes(b"test")
        (self.engine / "calls.txt").write_text("".join(
            f"{n}\t{mode}\treturned\t\n" for n in rows for mode in capture.MODES["plane"]))

    ## @brief Execute the CLI with test-local paths and verify its status against the JSON output.
    # @param engine Whether to submit a pre-existing plane capture.
    # @param numerics Select the reduced scope for the process exit status.
    # @param octave Optional folder for a diagnostic capture.
    # @return Full JSON summary.
    def invoke(self, engine=False, numerics=False, octave=None):
        args = ["--driver", str(self.driver), "--handoff", str(self.root), "--fixtures", str(self.data),
                "--output", str(self.root / "out")]
        if numerics:
            args.append("--numerics-only")
        if engine:
            args += ["--capture", str(self.engine)]
        if octave:
            args += ["--octave-capture", str(octave)]
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            code = release.main(args)
        report = json.loads(output.getvalue())
        self.assertEqual(code, compare.EXIT[report["requested_status"]])
        self.assertEqual(report["requested_status"], report["numerics" if numerics else "status"])
        return report

    ## @brief Numerical agreement alone cannot supply independent MATLAB evidence.
    def test_missing_engine(self):
        first = self.invoke()
        self.assertEqual(first["status"], "reference_unavailable")
        self.assertEqual(first["native_vs_workbook"], "pass")
        self.assertEqual(first["checks"]["native_decimal"]["within_tolerance"], 53)
        self.assertEqual(first["checks"]["matlab_adjusted"]["status"], "blocked")
        self.assertEqual(first["checks"]["matlab"]["status"], "reference_unavailable")
        second = self.invoke()
        self.assertNotEqual(first["directory"], second["directory"])
        for report in (first, second):
            directory = Path(report["directory"])
            for name, digest in report["artifacts"].items():
                self.assertEqual(compare.digest((directory / name).read_bytes()), digest)
            self.assertEqual(compare.digest((directory / "report.json").read_bytes()),
                             report["report_sha256"])

    ## @brief The explicit numerics scope cannot mark a strict release successful.
    def test_numerics_only(self):
        result = self.invoke(numerics=True)
        self.assertEqual(result["scope"], "numerics")
        self.assertEqual(result["numerics"], "pass")
        self.assertEqual(result["status"], "reference_unavailable")
        self.assertEqual(result["matlab"], "reference_unavailable")
        self.assertFalse(result["certified"])
        self.mass = .5000001
        self.assertEqual(self.invoke(numerics=True)["numerics"], "fail")
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.invoke(engine=True, numerics=True)

    ## @brief A conflicting archived value must remain visible without controlling native accuracy.
    def test_incompatible_targets(self):
        self.mass = .6
        self.capture(adjusted=self.mass)
        with patch.object(precision.moments, "disk", return_value=Decimal.from_float(self.mass)):
            result = self.invoke(True)
        self.assertEqual(result["native_math"], "pass")
        self.assertEqual(result["native_vs_workbook"], "fail")
        self.assertEqual(result["checks"]["native_workbook"]["within_tolerance"], 0)
        self.assertEqual(len(result["checks"]["native_decimal"]["incompatible_rows"]), 53)
        self.assertIn("native_workbook", result["diagnostics"])
        self.assertNotIn("native_workbook", result["required"])
        self.assertEqual(result["numerics"], "pass")
        self.assertEqual(result["status"], "pass")
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            code = compare.main(["pc2d", "--handoff", str(self.root), "--fixtures", str(self.data),
                                 str(Path(result["directory"]) / "native.csv")])
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(stream.getvalue())["outside_tolerance"], 53)

    ## @brief CLI argument omissions cannot silently select a weaker scope.
    def test_missing_args(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as exc:
            release.main([])
        self.assertNotEqual(exc.exception.code, 0)

    ## @brief A full run invokes a single native batch for all comparisons.
    def test_complete(self):
        self.capture()
        result = self.invoke(True)
        self.assertEqual(result["status"], "pass", result)
        self.assertFalse(result["certified"])
        self.assertEqual(result["checks"]["matlab_adjusted"]["within_tolerance"], 53)
        self.assertEqual(result["checks"]["matlab_adjusted"]["identical"], 53)
        self.assertEqual(generate.evaluate.call_count, 1)
        self.assertEqual([p for p in result["artifacts"] if p.endswith(".csv")], ["native.csv"])
        self.assertEqual(set(result["required"]),
                         {"inputs", "native", "driver_identity", "native_decimal", "matlab", "matlab_adjusted"})

    ## @brief Strict agreement uses the independently captured adjusted probability.
    def test_engine_disagreement(self):
        self.capture(adjusted=.5000001)
        result = self.invoke(True)
        self.assertEqual(result["checks"]["matlab_adjusted"]["within_tolerance"], 0)
        self.assertEqual(result["status"], "fail")
        self.assertEqual(result["matlab"], "fail")
        self.assertEqual(result["numerics"], "pass")

    ## @brief Optional Octave comparisons cannot replace MATLAB or affect its outcome.
    def test_optional_engine(self):
        self.capture(adjusted=.4, engine="octave")
        folder = self.root / "octave"
        self.engine.rename(folder)
        result = self.invoke(octave=folder)
        self.assertEqual(result["checks"]["octave_adjusted"]["status"], "fail")
        self.assertEqual(result["status"], "reference_unavailable")
        self.capture()
        result = self.invoke(True, octave=folder)
        self.assertEqual(result["status"], "pass")
        self.assertIn("octave_adjusted", result["diagnostics"])
        self.assertEqual(result["checks"]["octave_adjusted"]["within_tolerance"], 0)
        (folder / "runtime.txt").write_text("corrupt")
        result = self.invoke(True, octave=folder)
        self.assertEqual(result["checks"]["octave"]["status"], "invalid")
        self.assertEqual(result["checks"]["octave_adjusted"]["status"], "blocked")
        self.assertEqual(result["status"], "pass")

    ## @brief Fail adjusted numerical discrepancies and preserve independent metrics.
    def test_disagreements(self):
        self.capture()
        self.mass = .50000001
        result = self.invoke(True)
        self.assertEqual(result["status"], "fail")
        self.assertEqual(result["checks"]["native_workbook"]["within_tolerance"], 0)
        self.assertEqual(result["checks"]["native_decimal"]["within_tolerance"], 0)
        self.assertEqual(result["checks"]["matlab_adjusted"]["within_tolerance"], 0)
        self.mass = .5
        with patch.object(precision.moments, "disk", return_value=Decimal(".4")):
            result = self.invoke(True)
        self.assertEqual(result["matlab"], "pass")
        self.assertEqual(result["status"], "fail")

    ## @brief Neither failed candidate operations nor failed mathematical references can pass.
    def test_failures(self):
        self.mass = 0
        result = self.invoke()
        self.assertEqual(result["status"], "driver_failed")
        self.assertEqual(result["checks"]["native_decimal"]["status"], "blocked")
        self.mass = .5
        with patch.object(precision, "audit", side_effect=ArithmeticError("no convergence")):
            self.assertEqual(self.invoke()["checks"]["native_decimal"]["status"], "driver_failed")
        with patch.object(precision, "audit", return_value={"rows": [], "count": 0}):
            self.assertEqual(self.invoke()["status"], "invalid")

    ## @brief Reject workbook divergence, corrupted dimensions, wrong IDs and malformed XML.
    def test_workbook(self):
        for cell in ("", '<c r="J2"><v>.49</v></c>', '<c r="J2"><v>NaN</v></c>',
                     '<c r="J2"><v>.5</v></c><c r="J2"><v>.5</v></c>'):
            self.book.write_bytes(workbook(cell))
            self.pin()
            with self.subTest(cell=cell):
                self.assertEqual(self.invoke()["status"], "invalid")
        self.book.write_bytes(b"broken zip")
        self.pin()
        self.assertEqual(self.invoke()["status"], "invalid")

    ## @brief Every original message must exist, agree byte-for-byte and map to its worksheet row.
    def test_pins(self):
        (self.data / "case15.cdm").write_bytes(b"corrupt")
        self.assertEqual(self.invoke()["status"], "invalid")
        (self.data / "case15.cdm").unlink()
        self.assertEqual(self.invoke()["status"], "reference_unavailable")

    ## @brief Verify all original trace, MAT and runtime evidence and reject substitute engines.
    def test_capture(self):
        self.capture()
        runtime = self.engine / "runtime.txt"
        saved = runtime.read_text()
        runtime.write_text("octave\nsynthetic\ntest\n")
        self.assertEqual(self.invoke(True)["status"], "invalid")
        runtime.write_text(saved)
        mat = self.engine / "case2.mat"
        original = mat.read_bytes()
        mat.write_bytes(b"changed")
        self.assertEqual(self.invoke(True)["status"], "invalid")
        mat.write_bytes(original)
        meta = self.engine / "capture.json"
        info = json.loads(meta.read_bytes())
        info["cases"]["case2"]["modes"]["decoded"] = "skipped_decode_failed"
        meta.write_text(json.dumps(info))
        self.assertNotEqual(self.invoke(True)["status"], "pass")

    ## @brief A trusted capture cannot silently change source hashes or drop evidence.
    def test_source_provenance(self):
        self.capture()
        source = self.engine / "sources.json"
        original = source.read_bytes()
        metadata = json.loads(original)
        metadata["source_sha256"]["synthetic.m"] = compare.digest(b"replacement")
        source.write_text(json.dumps(metadata))
        self.assertEqual(self.invoke(True)["matlab"], "invalid")
        source.write_bytes(original)
        summary = self.engine / "capture.json"
        metadata = json.loads(summary.read_bytes())
        metadata["cases"]["case2"]["mat_sha256"] = None
        summary.write_text(json.dumps(metadata))
        self.assertEqual(self.invoke(True)["matlab"], "invalid")

    ## @brief Octave-only dependencies cannot appear in a trusted MATLAB report.
    def test_forbid_octave_support(self):
        self.capture()
        for name in ("sources.json", "capture.json"):
            source = self.engine / name
            original = source.read_bytes()
            data = json.loads(original)
            data["octave_support"] = capture.octave_profile()
            source.write_text(json.dumps(data))
            self.assertEqual(self.invoke(True)["matlab"], "invalid")
            source.write_bytes(original)

    ## @brief Keep platform-specific binary hashes and reject missing or inconsistent provenance.
    def test_octave_profile(self):
        modules = {"__datetime__.oct": "a"*64, "__ldml__.oct": "b"*64}
        profile = dict(capture.octave_profile(), modules=modules)
        fields = {"octave_support": profile}
        self.assertEqual(release.verify_support(fields, fields, "octave", "full"), fields)
        for bad in (dict(profile, archive_sha256="c"*64), dict(profile, strlength_sha256="c"*64),
                    dict(profile, modules={}), dict(profile, modules=dict(modules, extra="c"*64)),
                    dict(profile, modules={"__datetime__.oct": "invalid", "__ldml__.oct": "a"*64})):
            item = {"octave_support": bad}
            with self.assertRaises(ValueError):
                release.verify_support(item, item, "octave", "full")
        for source, report, mode in ((fields, {}, "full"), ({}, fields, "full"),
                                     (fields, fields, "plane")):
            with self.assertRaises(ValueError):
                release.verify_support(source, report, "octave", mode)

    ## @brief Verify live capture routing and keep a skipped reference operation distinct.
    def test_live_capture(self):
        self.capture()
        args = ["--handoff", str(self.root), "--fixtures", str(self.data), "--driver", str(self.driver),
                "--output", str(self.root / "out"), "--cara", str(self.root)]
        with patch.object(capture, "capture", return_value={"status": "driver_failed"}) as run:
            stream = io.StringIO()
            with contextlib.redirect_stdout(stream):
                code = release.main(args)
        self.assertEqual(code, 4)
        self.assertEqual(run.call_args.args[0].engine, "matlab")
        self.assertEqual(run.call_args.args[0].mode, "plane")
        report = json.loads(stream.getvalue())
        self.assertEqual(report["matlab"], "driver_failed")
        self.assertEqual(report["checks"]["matlab_adjusted"]["status"], "blocked")
        self.assertEqual(report["numerics"], "pass")

    ## @brief Change trace contents and recompute the corresponding capture hash.
    # @param data Replacement trace for the first synthetic case.
    def replace_trace(self, data):
        (self.engine / "case2.tsv").write_bytes(data)
        summary = self.engine / "capture.json"
        metadata = json.loads(summary.read_bytes())
        metadata["cases"]["case2"]["trace_sha256"] = compare.digest(data)
        summary.write_text(json.dumps(metadata))

    ## @brief Verify all input bits, trace field types, completeness and probability agreement.
    def test_trace_integrity(self):
        self.capture()
        data = (self.engine / "case2.tsv").read_bytes()
        for old, new in [(b"4024000000000000", b"4024000000000001"),
                         (b"IsPosDef\t1\t1\tlogical\t1", b"IsPosDef\t1\t1\tdouble\t3ff0000000000000"),
                         (b"adjustedPlane\treturned\tsz", b"adjustedPlane\treturned\tunknown"),
                         (b"Pc\t1\t1\tdouble\t3fe0000000000000", b"Pc\t1\t1\tdouble\t3fe0000000000001")]:
            with self.subTest(field=old):
                self.assertIn(old, data)
                self.replace_trace(data.replace(old, new, 1))
                self.assertEqual(self.invoke(True)["status"], "invalid")

    ## @brief The external geometry need not equal the native plane to compare adjusted mass.
    def test_independent_geometry(self):
        self.capture()
        data = (self.engine / "case2.tsv").read_bytes()
        self.replace_trace(data.replace(b"xm\t1\t1\tdouble\t3ff0000000000000",
                                        b"xm\t1\t1\tdouble\t3fe0000000000000"))
        self.assertEqual(self.invoke(True)["status"], "pass")

    ## @brief Binary differences inside numerical tolerance stay visible.
    def test_small_difference(self):
        self.capture(adjusted=.5000000000000001)
        result = self.invoke(True)
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["checks"]["matlab_adjusted"]["identical"], 0)

    ## @brief A threshold flip alone fails the independent engine check.
    def test_engine_flip(self):
        self.mass = 9.999999999999998e-8
        self.capture(adjusted=1.e-7)
        with patch.object(precision.moments, "disk", return_value=Decimal.from_float(self.mass)):
            result = self.invoke(True)
        check = result["checks"]["matlab_adjusted"]
        self.assertEqual(result["numerics"], "pass")
        self.assertEqual(check["within_tolerance"], 53)
        self.assertEqual(check["status"], "fail")
        self.assertEqual(len(check["flip_rows"]["1e-07"]), 53)

    ## @brief A threshold flip blocks a comparison even with sub-tolerance relative error.
    def test_decimal_flip(self):
        self.mass = 9.999999999999998e-8
        with patch.object(precision.moments, "disk", return_value=Decimal("1.0000000000001e-7")):
            check = self.invoke()["checks"]["native_decimal"]
            self.assertEqual(check["within_tolerance"], 53)
            self.assertEqual(check["status"], "fail")
            self.assertTrue(check["flip_rows"]["1e-07"])


if __name__ == "__main__":
    unittest.main()
