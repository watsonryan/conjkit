## @file test_generate.py
# @brief Exercise candidate generation through the production numerical kernels.
# @author Watson
"""Use only synthetic EME2000 messages and test-local digest pins."""

import contextlib
import csv
from decimal import Decimal
import io
import json
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import compare, generate, moments, precision, projection
else:
    import compare
    import generate
    import moments
    import precision
    import projection


## @brief Create an isotropic synthetic encounter with a two-second TCA correction.
# @param key Synthetic source message ID.
# @return KVN bytes with two RTN position blocks.
def fixture(key):
    lines = [f"MESSAGE_ID = {key}", "COMMENT HBR = 10 [m]", "COLLISION_PROBABILITY = 0.99"]
    for role, y, speed in [(1, 0, 7.5), (2, .002, 7.499)]:
        lines += [f"OBJECT = OBJECT{role}", "REF_FRAME = EME2000",
                  "X = 7000 [km]", f"Y = {y} [km]", "Z = 0 [km]",
                  "X_DOT = 0 [km/s]", f"Y_DOT = {speed} [km/s]", "Z_DOT = 0 [km/s]",
                  "CR_R = 50 [m**2]", "CT_R = 0 [m**2]", "CT_T = 50 [m**2]",
                  "CN_R = 0 [m**2]", "CN_T = 0 [m**2]", "CN_N = 50 [m**2]"]
    return ("\n".join(lines) + "\n").encode()


## @brief Draw one independent encounter with varying orientation, separation and aspect ratio.
# @param rng Local seeded generator, independent of the archived fixtures.
# @return Combined radius, two states and the lower triangles of both RTN blocks in SI.
def sampled_encounter(rng):
    ## @brief Sample a unit vector by normalizing a spherical Gaussian.
    # @return Three Cartesian direction cosines.
    def direction():
        vector = [rng.gauss(0., 1.) for _ in range(3)]
        length = math.hypot(*vector)
        return [x / length for x in vector]

    ## @brief Scale a fixed positive-definite correlation matrix by three RTN deviations.
    # @param r Radial standard deviation in meters.
    # @param t Transverse standard deviation in meters.
    # @param n Normal standard deviation in meters.
    # @return Lower triangle in square meters.
    def block(r, t, n):
        return [r*r, .12*r*t, t*t, -.27*r*n, .15*t*n, n*n]

    radial = direction()
    p = [7000000. * x for x in radial]
    v = [7500. * x for x in direction()]
    speed = rng.uniform(100., 12000.)
    dv = [speed * x for x in direction()]
    sigma = rng.uniform(4., 25.)
    major = sigma * 10**rng.uniform(.1, 4.)
    broad = rng.uniform(-3., 3.) * major
    narrow = rng.uniform(-6., 6.) * sigma
    offset = rng.uniform(-2., 2.)
    noise = direction()
    q = [p[i] + broad*radial[i] + narrow*noise[i] + offset*dv[i] for i in range(3)]
    w = [v[i] + dv[i] for i in range(3)]
    return [rng.uniform(.05, .7)*sigma, *p, *v, *block(major, sigma, 1.25*sigma),
            *q, *w, *block(.8*sigma, .5*sigma, 1.2*sigma)]


## @brief Check that only the documented fixture subset reaches the numerical driver.
class Decoder(unittest.TestCase):
    ## @brief Expect one binary64 rounding after the exact decimal shift, including near ties.
    def test_quantity_rounding(self):
        for token, expected in [
                ("7000.000002", "0x1.ab3f00020c49cp+22"),
                ("-7500000000005E-12", "-0x1.d4c000000157ap+12"),
                (".00100000000000000011102230246251565404236316680908203126",
                 "0x1.0000000000001p+0"),
                ("+5e-327", "0x0.0000000000001p-1022")]:
            with self.subTest(token=token):
                number = generate.quantity({"X": token+" [km]"}, "X", "km", 1000)
                self.assertEqual(number.hex(), expected)

    ## @brief Reject wrong units, invalid values, mislabeled objects and missing data.
    def test_invalid_messages(self):
        raw = fixture("case")
        for before, after in [(b"[km]", b"[m]"), (b"7000", b"NaN"), (b"7000", b"1e-900"),
                              (b"EME2000", b"ITRF"), (b"OBJECT2", b"OBJECT1"),
                              (b"CR_R", b"CT_R"), (b"case", b"other"),
                              (b"HBR = 10", b"HBR = 0"), (b"CN_R", b"MISSING")]:
            with self.subTest(after=after), self.assertRaises(ValueError):
                generate.decode("case", raw.replace(before, after, 1))


## @brief Drive the actual C++ estimator on a complete, temporary 53-case corpus.
class Candidate(unittest.TestCase):
    ## @brief Use the configured executable or build a private copy in a temporary directory.
    @classmethod
    def setUpClass(cls):
        if "CONJKIT_CANDIDATE" in os.environ:
            ## @brief C++ executable shared by the complete corpus tests.
            cls.driver = Path(os.environ["CONJKIT_CANDIDATE"])
            return
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        root = Path(__file__).resolve().parents[1]
        cls.driver = Path(temp.name) / "candidate"
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++23",
                        "-Icore/include", "-Iscreening/include", "-Iprobability/include",
                        "-ffp-contract=off", "-fno-fast-math", "validation/candidate.cpp",
                        "screening/encounter/encounter.cpp", "probability/planar/pc.cpp",
                        "-o", str(cls.driver)],
                       cwd=root, check=True)

    ## @brief Freeze independent synthetic reference values in reverse manifest order.
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        ## @brief Temporary root isolated from the external handoff.
        self.root = Path(temp.name)
        ## @brief Directory of generated CDMs and workbook placeholder.
        self.data = self.root / "fixtures"
        self.data.mkdir()
        ## @brief Synthetic index with independent analytic references.
        self.archive = self.root / "experiments/evidence/replay.csv"
        ## @brief Test-local digest manifest for all 54 input files.
        self.manifest = self.root / "experiments/replay/fixtures.sha256"
        self.archive.parent.mkdir(parents=True)
        self.manifest.parent.mkdir(parents=True)
        (self.data / generate.WORKBOOK).write_bytes(b"synthetic workbook")
        with self.archive.open("w", newline="") as stream:
            out = csv.writer(stream)
            out.writerow(["sheet_row", "id", "target", "reference", "disk"])
            for index in range(53):
                key = f"case{index:02}"
                (self.data / f"{key}.cdm").write_bytes(fixture(key))
                out.writerow([54-index, key, "Pc2D", -math.expm1(-.5), "poison"])
        self.pin()

    ## @brief Patch comparison constants within the test process only.
    def pin(self):
        with self.manifest.open("w") as stream:
            for path in sorted(self.data.iterdir()):
                stream.write(f"{compare.digest(path.read_bytes())}  {path.name}\n")
        pins = patch.multiple(compare, MANIFEST_SHA256=compare.digest(self.manifest.read_bytes()),
                             REPLAY_SHA256=compare.digest(self.archive.read_bytes()))
        pins.start()
        self.addCleanup(pins.stop)

    ## @brief Capture candidate bytes and status separately.
    # @param extra Additional command line options.
    # @return Exit code, CSV text and decoded diagnostic object.
    def invoke(self, *extra):
        output, diagnostic = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(diagnostic):
            code = generate.main(["--handoff", str(self.root), "--fixtures", str(self.data),
                                  "--driver", str(self.driver), *map(str, extra)])
        return code, output.getvalue(), json.loads(diagnostic.getvalue())

    ## @brief Check the independent projection and moment audit on the full analytic corpus.
    def test_precision_audit(self):
        args = ["--handoff", str(self.root), "--fixtures", str(self.data),
                "--driver", str(self.driver)]
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            self.assertEqual(precision.main(args), 0)
        report = json.loads(output.getvalue())
        self.assertEqual((report["status"], report["count"]), ("completed", 53))
        for stage in report["summary"].values():
            self.assertEqual(stage["within_tolerance"], 53)
        self.assertEqual(report["driver_sha256"], compare.digest(self.driver.read_bytes()))
        for row in report["rows"]:
            self.assertAlmostEqual(float(row["full"]), -math.expm1(-.5))
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(precision.main([*args[:-1], str(self.root / "absent")]), 4)
            self.manifest.write_text("corrupt")
            self.assertEqual(precision.main(args), 2)
            self.assertEqual(precision.main(["--handoff", str(self.root / "missing"),
                                             *args[2:]]), 3)

    ## @brief Verify row identity, SI conversion, TCA adjustment and comparison compatibility.
    def test_full_candidate(self):
        code, output, report = self.invoke()
        self.assertEqual((code, report["raw_files_verified"]), (0, 54))
        rows = list(csv.DictReader(io.StringIO(output)))
        self.assertEqual(len(rows), 53)
        self.assertEqual((rows[0]["id"], rows[0]["sheet_row"]), ("case52", "2"))
        self.assertAlmostEqual(float(rows[0]["offset_s"]), 2.)
        self.assertAlmostEqual(float(rows[0]["speed_mps"]), 1.)
        self.assertAlmostEqual(float(rows[0]["miss_m"]), 0.)
        self.assertAlmostEqual(float(rows[0]["disk"]), -math.expm1(-.5))
        candidate = self.root / "out.csv"
        candidate.write_text(output)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(compare.main(["pc2d", "--handoff", str(self.root),
                                           "--fixtures", str(self.data), str(candidate)]), 0)

    ## @brief Both invocation forms use the same compensated worker and output schema.
    def test_only_native(self):
        code, csv_text, report = self.invoke()
        self.assertEqual((code, report["mode"]), (0, "native"))
        self.assertEqual((code, csv_text, report), self.invoke("--mode", "native"))
        self.assertNotIn("mode", next(csv.DictReader(io.StringIO(csv_text))))
        request = "2 " + " ".join(map(repr, generate.decode("case", fixture("case")))) + "\n"
        outputs = []
        for args in ([], ["native"]):
            result = subprocess.run([str(self.driver.resolve()), *args], input=request,
                                    text=True, capture_output=True, check=True)
            self.assertEqual(result.stdout.split()[:3], ["2", "native", "ok"])
            self.assertEqual(result.stderr, "")
            outputs.append(result.stdout)
        self.assertEqual(*outputs)

    ## @brief Reject removed arithmetic paths and trace flags before producing any estimates.
    def test_retired_modes(self):
        modes = ("shifted", "reference", "reference-raw", "workbook", "workbook-raw")
        request = "2 " + " ".join(map(repr, generate.decode("case", fixture("case")))) + "\n"
        for args in ([(mode,) for mode in modes] + [("--trace",), ("native", "--trace"),
                                                   ("reference", "--trace"), ("workbook", "--trace")]):
            with self.subTest(worker=args):
                result = subprocess.run([str(self.driver.resolve()), *args], input=request,
                                        text=True, capture_output=True)
                self.assertEqual((result.returncode, result.stdout), (2, ""))
                self.assertIn("native", result.stderr)
        for args in ([("--mode", mode) for mode in modes] + [("--trace",), ("--plane-capture", "x")]):
            with self.subTest(generator=args):
                with self.assertRaises(SystemExit) as failure:
                    self.invoke(*args)
                self.assertEqual(failure.exception.code, 2)

    ## @brief Retain a small separation while crossing a binary exponent boundary at TCA.
    def test_small_separation(self):
        path = self.data / "case00.cdm"
        data = path.read_bytes().replace(b"X = 7000", b"X = 8388.607", 1)
        data = data.replace(b"X = 7000", b"X = 8388.60700000002").replace(b"X_DOT = 0", b"X_DOT = 1")
        path.write_bytes(data)
        self.pin()
        a, b = 8388.607 * 1000, 8388.60700000002 * 1000
        self.assertNotEqual(b - a, (b + 2000) - (a + 2000))
        code, output, _ = self.invoke()
        self.assertEqual(code, 0)
        row = list(csv.DictReader(io.StringIO(output)))[-1]
        self.assertEqual(float(row["miss_m"]), b - a)

    ## @brief Test stable projection against independent moments on oblique narrow ellipses.
    def test_oblique_elongated(self):
        ## @brief Rotate both absolute states through a half turn around (1, 2, 2).
        # @param x First Cartesian component.
        # @param y Second Cartesian component.
        # @param z Third Cartesian component.
        # @return Three rotated components.
        def rotate(x, y, z):
            return ((-7*x + 4*y + 4*z)/9, (4*x - y + 8*z)/9, (4*x + 8*y - z)/9)

        cases = {}
        for exponent in (20, 26, 32, 35, 38):
            for sense in (-1, 1):
                distance = 2 ** (exponent // 2)
                values = [1., *rotate(4200000, 5600000, 0), *rotate(-6000, 4500, 0),
                          2**exponent, 1, 3, 2, -.5, 2,
                          *rotate(4200000 + .6*distance - 4, 5600000 + .8*distance + 3, 5*sense),
                          *rotate(-6000, 4500, 5*sense), 4, .5, 2, -.25, .5*sense, 3]
                cases[2 + len(cases)] = (f"oblique-{exponent}-{sense}", list(map(float, values)))
        for row in generate.evaluate(self.driver, cases):
            with self.subTest(case=row["id"]):
                values = cases[row["sheet_row"]][1]
                if values[7] == 2**38:
                    # The variance ratio is below the disk estimator's 1e-10 floor.
                    self.assertEqual(row["status"], "pc.ill_conditioned")
                    continue
                self.assertEqual(row["status"], "ok")
                target = moments.disk(*projection.project(values))
                error = precision.relative(Decimal.from_float(float(row["disk"])), target)
                self.assertLessEqual(error, Decimal(str(compare.RTOL)))

    ## @brief Check 128 seeded encounters against independent projection and disk integration.
    def test_sampled_encounters(self):
        rng = random.Random(20261218)
        for batch in range(4):
            cases = {i + 2: (f"sample-{32*batch + i}", sampled_encounter(rng)) for i in range(32)}
            for row in generate.evaluate(self.driver, cases):
                with self.subTest(case=row["id"]):
                    self.assertEqual(row["status"], "ok")
                    expected = moments.disk(*projection.project(cases[row["sheet_row"]][1]))
                    actual = Decimal.from_float(float(row["disk"]))
                    self.assertLessEqual(precision.relative(actual, expected), Decimal(str(compare.RTOL)))
                    for cut in map(Decimal.from_float, compare.THRESHOLDS):
                        self.assertEqual(actual >= cut, expected >= cut)

    ## @brief Check the principal spread of a plane rotated 45 degrees by correlated RTN errors.
    def test_principal_geometry(self):
        path = self.data / "case00.cdm"
        data = path.read_bytes().replace(b"X = 7000", b"X = 7000.003", 1)
        data = data.replace(b"Y = 0.002", b"Y = 0").replace(b"CN_R = 0", b"CN_R = 15")
        path.write_bytes(data)
        self.pin()
        code, output, _ = self.invoke()
        self.assertEqual(code, 0)
        row = list(csv.DictReader(io.StringIO(output)))[-1]
        self.assertAlmostEqual(float(row["sigma_major_m"]), math.sqrt(130))
        self.assertAlmostEqual(float(row["sigma_minor_m"]), math.sqrt(70))
        for k in ("mean_x_m", "mean_y_m"):
            self.assertAlmostEqual(abs(float(row[k])), 3 / math.sqrt(2))

    ## @brief Keep a failing row and all surrounding successes for diagnosis.
    def test_invalid_covariance(self):
        case = self.data / "case00.cdm"
        case.write_bytes(case.read_bytes().replace(b"CR_R = 50", b"CR_R = 0", 1))
        self.pin()
        code, output, report = self.invoke()
        rows = list(csv.DictReader(io.StringIO(output)))
        self.assertEqual((code, report["status"], len(rows)), (4, "driver_failed", 53))
        self.assertEqual(rows[-1]["status"], "encounter.bad_covariance")
        self.assertEqual(rows[-1]["disk"], "")
        self.assertEqual(rows[0]["status"], "ok")

    ## @brief Require positive support for a mass rounded to one in a centered circular encounter.
    def test_rounded_one(self):
        values = generate.decode("unit", fixture("unit").replace(b"Y = 0.002", b"Y = 0"))
        values[0] = 100.
        cases = {2: ("unit", values)}
        record, = generate.evaluate(self.driver, cases)
        self.assertEqual((record["status"], record["disk"]), ("ok", "1"))
        for response in ("2 native ok 0 1 0 0 0 100 0 100 10 10 0 0 1",
                         "2 native rounded_one 0 1 0 0 0 100 0 100 10 10 1 0 1",
                         "2 native rounded_one 0 1 0 0 0 100 0 100 10 10 0 0 0.8"):
            result = subprocess.CompletedProcess([], 0, stdout=response)
            with patch.object(generate.subprocess, "run", return_value=result):
                with self.assertRaises(generate.DriverFailed):
                    generate.evaluate(self.driver, cases)

    ## @brief Retain prepared geometry when the probability is outside numerical range.
    def test_unresolved_disk(self):
        case = self.data / "case11.cdm"
        case.write_bytes(case.read_bytes().replace(b"HBR = 10", b"HBR = 1000000"))
        self.pin()
        code, output, report = self.invoke()
        rows = {row["id"]: row for row in csv.DictReader(io.StringIO(output))}
        failed = rows["case11"]
        self.assertEqual(code, 4)
        self.assertEqual(report["failures"], {"case11": "pc.numerical_range"})
        self.assertEqual((failed["disk"], failed["sigma_major_m"]), ("", ""))
        self.assertAlmostEqual(float(failed["miss_m"]), 0.)

    ## @brief Reject duplicate or incomplete worker output before producing any CSV.
    def test_malformed_response(self):
        result = subprocess.CompletedProcess([], 0, stdout="2 native ok\n" * 53)
        with patch.object(generate.subprocess, "run", return_value=result):
            self.assertEqual(self.invoke()[:2], (4, ""))
            result.stdout = "2 native encounter.undefined_rtn\n" * 53
            self.assertEqual(self.invoke()[:2], (4, ""))
            result.stdout = "".join(f"{i} shifted encounter.undefined_rtn\n" for i in range(2, 55))
            self.assertEqual(self.invoke()[:2], (4, ""))
            result.stdout = "".join(f"{i} native reference.undefined_frame\n" for i in range(2, 55))
            self.assertEqual(self.invoke()[:2], (4, ""))
            result.stdout = ""
            self.assertEqual(self.invoke()[:2], (4, ""))

    ## @brief Confirm that changing the archive's score leaves candidates unchanged.
    def test_independent_of_scores(self):
        code, original, _ = self.invoke()
        self.assertEqual(code, 0)
        data = self.archive.read_text().replace(repr(-math.expm1(-.5)), "1e-30")
        self.assertIn("1e-30", data)
        self.archive.write_text(data)
        self.pin()
        self.assertEqual(self.invoke()[:2], (0, original))

    ## @brief Distinguish unavailable files from a corrupted original.
    def test_reference_failures(self):
        for path in (self.manifest, self.archive, self.data / generate.WORKBOOK,
                     self.data / "case45.cdm"):
            with self.subTest(path=path):
                content = path.read_bytes()
                path.write_bytes(content + b" ")
                self.assertEqual(self.invoke()[:2], (2, ""))
                path.unlink()
                self.assertEqual(self.invoke()[:2], (3, ""))
                path.write_bytes(content)

    ## @brief A missing worker cannot report a successful comparison.
    def test_no_driver(self):
        self.driver = self.root / "absent"
        self.assertEqual(self.invoke()[:2], (4, ""))


if __name__ == "__main__":
    unittest.main()
