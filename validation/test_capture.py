## @file test_capture.py
# @brief Exercise isolated source staging and analytic capture reports without vendor code.
# @author Watson
"""Synthetic reference capture checks. No external handoff or engine is needed."""

import argparse
import contextlib
import csv
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import unittest
from unittest.mock import patch

if __package__:
    from . import capture, compare, test_plane_inputs
else:
    import capture
    import compare
    import test_plane_inputs


## @brief Test the staging process using a temporary Git tree without external functions.
class Capture(unittest.TestCase):
    ## @brief Reuse the isolated fixture and Git pin setup from binary input tests.
    def setUp(self):
        ## @brief Synthetic input workspace with local Git objects and pinned raw messages.
        self.bundle = test_plane_inputs.PlaneInputs()
        self.addCleanup(self.bundle.doCleanups)
        self.bundle.setUp()
        ## @brief Empty directory in which the isolated source tree is materialized.
        self.stage = self.bundle.handoff / "private"
        self.stage.mkdir()

    ## @brief Verify that staging needs only fixture bytes and case IDs, even in a sparse tree.
    def test_sparse_source(self):
        b = self.bundle
        absent = b.sources[1]
        original = absent.read_bytes()
        absent.unlink()
        self.assertEqual(len(capture.stage_sources(b.root, self.stage)), 10)
        self.assertEqual((self.stage / "sdk" / absent.relative_to(b.root)).read_bytes(), original)
        self.assertFalse(absent.exists())
        rows = capture.stage_cases(b.handoff, b.root, self.stage)
        ordered = (self.stage / "cases.txt").read_text().splitlines()
        self.assertEqual(ordered, [rows[n] for n in range(2, 55)])
        staged = self.stage / "sdk" / b.fixtures.relative_to(b.root)
        self.assertEqual(len(list(staged.glob("*.cdm"))), 53)
        self.assertFalse(list(staged.glob("*.xlsx")))

    ## @brief Neither a dirty present source nor changed original bytes may be used.
    def test_modified_files(self):
        b = self.bundle
        b.sources[0].write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "modified reference"):
            capture.stage_sources(b.root, self.stage)
        (b.fixtures / "case16.cdm").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            capture.stage_cases(b.handoff, b.root, self.stage)

    ## @brief Preserve missing-engine and existing-destination errors without starting a process.
    def test_no_engine_or_existing_output(self):
        b = self.bundle
        args = ["--engine", "matlab", "--mode", "plane", "--output", str(self.stage),
                "--cara", str(b.root), "--handoff", str(b.handoff)]
        for available, status in ((None, 3), ("engine", 2)):
            out = io.StringIO()
            with patch.object(capture.shutil, "which", return_value=available), \
                    contextlib.redirect_stdout(out):
                self.assertEqual(capture.main(args), status)
            self.assertEqual(compare.EXIT[json.loads(out.getvalue())["status"]], status)
            self.assertFalse(list(self.stage.iterdir()))

    ## @brief Decoder failures and skipped branches are recorded even for a complete trace.
    def test_full_call_failure(self):
        entries = []
        for mode in capture.MODES["full"]:
            status = "exception" if mode in ("decoded", "forcedThree") else "skipped_decode_failed"
            entries.append(f"{mode}\t{status}\t-\t-\t-\t-\t-\n")
        (self.stage / "case.mat").write_bytes(b"stored failure")
        trace = self.stage / "case.tsv"
        trace.write_text(compare.TRACE_HEADER + "".join(entries))
        report = capture.collect(self.stage, {2: "case"}, "full")
        self.assertEqual(report["status"], "driver_failed")
        self.assertEqual(report["driver_failures"]["case"]["crossOff"], "skipped_decode_failed")
        trace.write_text(compare.TRACE_HEADER + "".join(entries[:-1]))
        with self.assertRaises(capture.CaptureFailed):
            capture.collect(self.stage, {2: "case"}, "full")

    ## @brief Keep a successful raw call and a failed adjusted call distinct in the CSV.
    def test_plane_partial(self):
        trace = (compare.TRACE_HEADER +
                 "decoded\treturned\t-\t-\t-\t-\t-\n"
                 "decoded\treturned\tinputs\t1\t1\tdouble\t3ff0000000000000\n"
                 "rawPlane\treturned\t-\t-\t-\t-\t-\n"
                 "rawPlane\treturned\tPc\t1\t1\tdouble\t3fc0000000000000\n"
                 "adjustedPlane\texception\t-\t-\t-\t-\t-\n")
        (self.stage / "case.tsv").write_text(trace)
        (self.stage / "case.mat").write_bytes(b"stored failure")
        self.assertEqual(capture.collect(self.stage, {2: "case"}, "plane")["status"],
                         "driver_failed")
        with (self.stage / "pc.csv").open() as table:
            raw, adjusted = csv.DictReader(table)
        self.assertEqual((raw["target"], raw["disk"]), ("Pc2D_NoAdj", "0.125"))
        self.assertEqual((adjusted["status"], adjusted["disk"]), ("exception", ""))

    ## @brief Parse the whole shared driver, including inactive Octave branches, as MATLAB.
    @unittest.skipUnless(shutil.which("mh_style"), "optional MISS_HIT MATLAB parser unavailable")
    def test_matlab_syntax(self):
        script = Path(capture.__file__).with_name("capture_sdk.m")
        result = subprocess.run(
            ["mh_style", "--matlab", "2021a", "--no-style", "--single", "--ignore-config",
             "--input-encoding", "utf-8", str(script)], capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    ## @brief Reject an unpinned Octave dependency or the wrong study before launching a job.
    def test_octave_package_scope(self):
        archive = self.stage / "changed.tar.gz"
        archive.write_bytes(b"unverified package")
        args = argparse.Namespace(handoff=self.bundle.handoff, cara=self.bundle.root,
                                  octave_datatypes=archive)
        for engine, mode, reason in (("matlab", "full", "only for Octave full"),
                                     ("octave", "plane", "only for Octave full"),
                                     ("octave", "full", "SHA-256")):
            with self.subTest(engine=engine, mode=mode):
                args.engine, args.mode = engine, mode
                args.output = self.stage / (engine + "-" + mode)
                with patch.object(capture.shutil, "which", return_value="unused"), \
                        self.assertRaisesRegex(ValueError, reason):
                    capture.capture(args)
                self.assertFalse(args.output.exists())

    ## @brief Exercise all supported full-mode return paths using synthetic engine functions.
    @unittest.skipUnless(shutil.which("octave-cli"), "optional Octave engine unavailable")
    def test_full_mode_octave(self):
        pc = "DistributedMatlab/ProbabilityOfCollision/"
        reader = "DistributedMatlab/Utils/CDMAnalysis/"
        functions = {
            reader + "read_cdm": "",
            "DistributedMatlab/Utils/CovarianceTransformations/RIC2ECI": "",
            pc + "Utils/FindNearbyCA": "", pc + "PcCircle": "", pc + "PcMultiStepWithSDMC": "",
            reader + "ConjDecoder": (
                "function [a,b,c,d,e,f,r,p] = ConjDecoder(file)\n"
                "a=[1 2 3]; b=[4 5 6]; c=eye(6); d=-a; e=-b; f=c; r=2;\n"
                "p=struct('apply_covXcorr_corrections',true);\nend\n"),
            pc + "PcMultiStep": (
                "function [mass,info] = PcMultiStep(a,b,c,d,e,f,r,p)\n"
                "mass=0.25; info=struct('correction',p.apply_covXcorr_corrections,"
                "'PcMethod','synthetic branch');\nend\n"),
            "DataFiles/PcTestCaseCDMs/PcMultiStep_FromCDM": (
                "function [p,q,r] = PcMultiStep_FromCDM(file)\n"
                "assert(nargout == 3); p=0.25; q=0.5; r=0.75;\nend\n"),
        }
        rows = capture.stage_cases(self.bundle.handoff, self.bundle.root, self.stage)
        for path, body in functions.items():
            dest = self.stage / "sdk" / (path + ".m")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(body or f"function {dest.stem}()\nend\n")
        output = self.stage / "recorded"
        output.mkdir()
        shutil.copyfile(Path(capture.__file__).with_name("capture_sdk.m"),
                        self.stage / "capture_sdk.m")
        subprocess.run(["octave-cli", "-qf", "--no-history", "--eval", "capture_sdk('full')"],
                       env=dict(os.environ, CONJKIT_CAPTURE=str(output), OCTAVE_PATH=""),
                       cwd=self.stage, check=True, timeout=90)
        self.assertEqual(capture.collect(output, rows, "full")["status"], "pass")
        runtime = (output / "runtime.txt").read_text().splitlines()
        self.assertEqual(runtime[0], "octave")
        self.assertGreaterEqual(len(runtime), 4)
        entries, _ = compare.trace_rows((output / "case2.tsv").read_bytes())
        for mode, flag in (("rawDefault", "1"), ("crossOff", "0")):
            self.assertEqual(entries[(mode, "out.correction", "1", "1")], ("logical", flag))
        self.assertEqual(entries[("forcedThree", "Nc3D", "1", "1")],
                         ("double", "3fe8000000000000"))
        self.assertIn("synthetic branch", (output / "calls.txt").read_text())


if __name__ == "__main__":
    unittest.main()
