## @file test_compare.py
# @brief Exercise reference checks with synthetic inputs and intentional failures.
# @author Watson
"""Offline tests with synthetic inputs. No reference distribution is required."""

import contextlib
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import compare
else:
    import compare


## @brief Return a content digest for a temporary fixture.
# @param content Synthetic bytes to hash.
# @return Hexadecimal SHA-256 digest.
def sha(content):
    return hashlib.sha256(content).hexdigest()


class Run(unittest.TestCase):
    """Create an isolated test directory and invoke the CLI in-process."""

    def setUp(self):
        """Create a fresh workspace for one test."""
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        ## @brief Isolated base directory of this test.
        self.root = Path(temp.name)

    ## @brief Capture the exit code and parsed JSON result.
    # @param args CLI arguments including the subcommand.
    # @return Exit code and decoded report.
    def invoke(self, *args):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            rc = compare.main(list(map(str, args)))
        return rc, json.loads(output.getvalue())


class WorkbookTest(Run):
    """Cover the workbook and full-corpus gates."""

    def setUp(self):
        """Create a 53-case bundle and replace the two digest pins during this test."""
        super().setUp()
        ## @brief Synthetic fixtures checked by the pinned manifest.
        self.data = self.root / "fixtures"
        self.data.mkdir()
        ## @brief CSV path used as the input to the scorer.
        self.candidate = self.root / "candidate.csv"
        ## @brief Shared column order for both CSV files.
        self.header = ["id", "sheet_row", "target", "status", "disk", "reference"]
        ## @brief Mutable records used to inject individual mismatches.
        self.rows = []
        for i in range(53):
            p = [1e-8, 1e-7, 1e-6, 1e-4, .25][i % 5]
            self.rows.append([f"case{i}", i + 2, "Pc2D", "ok", repr(p), "bogus"])
        ## @brief Synthetic frozen workbook table.
        self.reference = self.root / "experiments/evidence/replay.csv"
        ## @brief Synthetic digest list for all 54 fixture files.
        self.manifest = self.root / "experiments/replay/fixtures.sha256"
        for path in (self.reference, self.manifest):
            path.parent.mkdir(parents=True)
        with self.reference.open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(self.header)
            for row in self.rows:
                writer.writerow(row[:4] + ["0", row[4]])
        files = [row[0] + ".cdm" for row in self.rows] + ["CARA_PcMethod_Test_Conjunctions.xlsx"]
        with self.manifest.open("w") as f:
            for name in files:
                content = name.encode()
                (self.data / name).write_bytes(content)
                f.write(f"{sha(content)}  {name}\n")
        pins = patch.multiple(compare, REPLAY_SHA256=sha(self.reference.read_bytes()),
                             MANIFEST_SHA256=sha(self.manifest.read_bytes()))
        pins.start()
        self.addCleanup(pins.stop)

    ## @brief Write the current candidate CSV and compare it to the synthetic references.
    # @param args Extra comparison options.
    # @return Exit code and decoded report.
    def run_csv(self, *args):
        with self.candidate.open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(self.header)
            writer.writerows(self.rows)
        handoff = self.root
        return self.invoke("pc2d", "--handoff", handoff, self.candidate, *args)

    def test_match_by_id_with_optional_unadjusted_rows(self):
        """Select adjusted records by ID and ignore candidate-supplied reference fields."""
        self.rows.reverse()
        self.rows.append(["case1", 3, "Pc2D_NoAdj", "ok", "0", "0"])
        rc, out = self.run_csv("--fixtures", self.data)
        self.assertEqual((rc, out["status"], out["identical"]), (0, "pass", 53))
        self.assertEqual(out["raw_files_verified"], 54)
        self.assertEqual(out["candidate_sha256"], sha(self.candidate.read_bytes()))

    ## @brief Score only the requested column and require all 53 unadjusted rows.
    def test_unadjusted_gate(self):
        with self.reference.open("a", newline="") as stream:
            writer = csv.writer(stream)
            for row in self.rows:
                writer.writerow(row[:2] + ["Pc2D_NoAdj", "ok", "0", "0.125"])
        self.rows += [r[:2] + ["Pc2D_NoAdj", "ok", ".125", "ignored"] for r in self.rows]
        with patch.object(compare, "REPLAY_SHA256", sha(self.reference.read_bytes())):
            self.assertEqual(self.run_csv()[0], 0)
            handoff = self.root
            args = ("pc2d-raw", "--handoff", handoff, self.candidate)
            code, report = self.invoke(*args)
            self.assertEqual((code, report["target"], report["identical"]), (0, "Pc2D_NoAdj", 53))
            self.rows[-1][4] = "0.5"
            self.assertEqual(self.run_csv()[0], 0)
            code, report = self.invoke(*args)
            self.assertEqual((code, report["outside_rows"]), (1, [54]))
            self.rows.pop()
            self.assertEqual(self.run_csv()[0], 0)
            self.assertEqual(self.invoke(*args)[0], 2)

    def test_flips_fail_even_within_tolerance(self):
        """Expect failure for a one-ULP crossing of each of the four cuts."""
        for row in self.rows[:4]:
            row[4] = repr(math.nextafter(float(row[4]), 0))
        rc, out = self.run_csv()
        self.assertEqual((rc, out["within_tolerance"]), (1, 53))
        self.assertEqual(sorted(out["flip_rows"].values()), [[2], [3], [4], [5]])
        self.assertEqual([x["ulp_distance"] for x in out["differences"]], [1] * 4)

    def test_ties_pass_despite_last_bit_difference(self):
        """Keep tolerance, threshold direction, and bit identity independent."""
        self.rows[0][4] = repr(math.nextafter(1e-8, 1))
        rc, out = self.run_csv()
        self.assertEqual((rc, out["status"], out["identical"]), (0, "pass", 52))

    def test_absolute_relative_and_identity_are_separate(self):
        """Check that the largest absolute and relative errors occur on different rows."""
        self.rows[0][4:] = ["0", "0"]
        self.rows[4][4:] = ["0.26", "0.26"]
        self.rows[5][4] = repr(math.nextafter(1e-8, 1))
        rc, out = self.run_csv()
        self.assertEqual((rc, out["identical"], out["outside_rows"]), (1, 50, [2, 6]))
        self.assertEqual(out["worst_relative"]["sheet_row"], 2)
        self.assertEqual(out["worst_absolute"]["sheet_row"], 6)

    ## @brief Report agreement at the reference integration tolerance beside the strict score.
    def test_agreement_is_scored_beside_reproduction(self):
        self.rows[0][4] = repr(1e-8 * (1 + 1e-8))
        rc, out = self.run_csv()
        self.assertEqual((rc, out["status"], out["outside_rows"]), (1, "fail", [2]))
        self.assertEqual(out["agreement"], dict(
            status="pass", relative_tolerance=1e-6, absolute_tolerance=1e-300,
            within_tolerance=53, outside_rows=[]))
        self.rows[1][4] = repr(1e-7 * (1 + 1e-5))
        agreement = self.run_csv()[1]["agreement"]
        self.assertEqual((agreement["status"], agreement["within_tolerance"],
                          agreement["outside_rows"]), ("fail", 52, [3]))

    ## @brief A changed threshold decision is a disagreement at any tolerance.
    def test_agreement_requires_the_same_decisions(self):
        self.rows[0][4] = repr(math.nextafter(1e-8, 0))
        agreement = self.run_csv()[1]["agreement"]
        self.assertEqual((agreement["status"], agreement["within_tolerance"]), ("fail", 53))

    def test_reject_bad_values_and_identity(self):
        """Reject incorrect IDs, wrong rows, invalid status and malformed numbers."""
        for index, replacements in [
            (0, ["case100", "case1"]), (1, [0, 3, "02"]), (2, ["Pc2D_NoAdj", "other"]),
            (3, ["failed"]), (4, ["", "-1", "-1e-999", "1e-999", "NaN", "Infinity",
                                  "1.00000000000000001", "1_0", " 1", "1e400"]),
        ]:
            original = self.rows[0][index]
            for value in replacements:
                with self.subTest(index=index, value=value):
                    self.rows[0][index] = value
                    self.assertEqual(self.run_csv()[0], 2)
            self.rows[0][index] = original

    def test_missing_duplicate_and_ragged(self):
        """Reject incomplete tables, duplicate IDs, bad headers and short rows."""
        self.rows.pop()
        self.assertEqual(self.run_csv()[0], 2)
        self.rows.append(self.rows[0])
        self.assertEqual(self.run_csv()[0], 2)
        self.rows[-1] = ["short"]
        self.assertEqual(self.run_csv()[0], 2)
        self.header[-1] = "id"
        self.assertEqual(self.run_csv()[0], 2)

    def test_reference_and_raw_hashes(self):
        """Distinguish a missing reference from invalid hashes."""
        for path in [self.reference, self.manifest, self.data / "case0.cdm"]:
            original = path.read_bytes()
            path.write_bytes(original + b"\n")
            self.assertEqual(self.run_csv("--fixtures", self.data)[0], 2)
            path.write_bytes(original)
        self.reference.unlink()
        rc, out = self.run_csv()
        self.assertEqual((rc, out["status"]), (3, "reference_unavailable"))


    def set_captures(self):
        """Write two complete synthetic directories of four-mode trace files."""
        ref, candidate = self.root / "ref", self.root / "new"
        ref.mkdir()
        candidate.mkdir()
        body = "mode\tstatus\tfield\trow\tcolumn\ttype\tvalue\n"
        for mode in ("decoded", "rawDefault", "crossOff", "forcedThree"):
            body += f"{mode}\treturned\t-\t-\t-\t-\t-\n"
            body += f"{mode}\treturned\tvalue\t1\t1\tdouble\t3ff0000000000000\n"
        for key, *_ in self.rows:
            for folder in [ref, candidate]:
                (folder / (key + ".tsv")).write_text(body)
        return ref, candidate

    def test_trace_set_matches_by_case_and_reports_every_difference(self):
        """Collect all numerical mismatches even when another case fails to execute."""
        ref, new = self.set_captures()
        args = ["trace-set", "--handoff", self.root, ref, new]
        rc, out = self.invoke(*args)
        self.assertEqual((rc, out["count"], out["status"]), (0, 53, "pass"))
        for name in ["case42", "case27"]:
            path = new / f"{name}.tsv"
            path.write_text(path.read_text().replace("3ff0000000000000", "3ff0000000000001"))
        rc, out = self.invoke(*args)
        self.assertEqual((rc, out["status"]), (1, "fail"))
        self.assertEqual(out["failed_cases"], ["case27", "case42"])
        self.assertEqual(len(out["cases"]["case42"]["differences"]), 4)
        (new / "case1.tsv").write_text(
            "mode\tstatus\tfield\trow\tcolumn\ttype\tvalue\n"
            "decoded\texception\t-\t-\t-\t-\t-\n")
        rc, out = self.invoke(*args)
        self.assertEqual((rc, out["driver_failures"]), (4, ["case1"]))
        self.assertEqual(out["failed_cases"], ["case27", "case42"])

    def test_trace_set_rejects_incomplete_batches(self):
        """Reject unknown case names, missing files or partial reference modes."""
        ref, new = self.set_captures()
        args = ["trace-set", "--handoff", self.root, ref, new]
        extra = new / "extra.tsv"
        extra.write_text("unexpected")
        self.assertEqual(self.invoke(*args)[0], 2)
        extra.unlink()
        new_file = new / "case0.tsv"
        text = new_file.read_text()
        new_file.unlink()
        self.assertEqual(self.invoke(*args)[0], 2)
        new_file.write_text(text)
        subset = "\n".join(text.splitlines()[:3]) + "\n"
        ref_file = ref / "case0.tsv"
        for path in [ref_file, new_file]:
            path.write_text(subset)
        self.assertEqual(self.invoke(*args)[0], 2)
        ref_file.unlink()
        self.assertEqual(self.invoke(*args)[0], 3)


## @brief Mode declaration for the sample trace.
RETURNED = ["decoded", "returned", "-", "-", "-", "-", "-"]
## @brief Logical field used to detect a branch change.
BRANCH_FLAG = ["decoded", "returned", "params.branch", "1", "1", "logical", "1"]


class TraceTest(Run):
    """Check binary64, logical and structural trace differences."""

    ## @brief Write two traces and compare them field by field.
    # @param reference Reference TSV records.
    # @param candidate Candidate TSV records.
    # @return Exit code and decoded report.
    def compare_traces(self, reference, candidate):
        paths = []
        for basename, rows in (("ref", reference), ("new", candidate)):
            path = self.root / f"{basename}.tsv"
            with path.open("w") as f:
                f.write("mode\tstatus\tfield\trow\tcolumn\ttype\tvalue\n")
                for row in rows:
                    f.write("\t".join(row) + "\n")
            paths.append(path)
        return self.invoke("trace", *paths)

    ## @brief Encode a single double in a specified matrix row.
    # @param x Value to encode.
    # @param row One-based row number.
    # @return One binary64 trace field.
    def number(self, x, row=1):
        return ["decoded", "returned", "r1", str(row), "1", "double", struct.pack(">d", x).hex()]

    def test_coordinates_not_file_order(self):
        """Match fields by name and matrix index even after reordering."""
        rows = [RETURNED, BRANCH_FLAG, self.number(1.5), self.number(2.0, 2)]
        rc, out = self.compare_traces(rows, [RETURNED, *reversed(rows[1:])])
        self.assertEqual((rc, out["status"], out["differences"]), (0, "pass", []))

    def test_preserve_negative_zero_and_adjacent_negative_numbers(self):
        """Distinguish bit equality from numeric equality across the sign boundary."""
        rc, out = self.compare_traces(
            [RETURNED, self.number(-0.), self.number(-1., 2)],
            [RETURNED, self.number(0.), self.number(math.nextafter(-1., 0.), 2)])
        self.assertEqual(rc, 1)
        zero, one = out["differences"]
        self.assertEqual((zero["ulp_distance"], zero["xor_hex"]), (0, "8000000000000000"))
        self.assertIsNone(zero["relative_error"])
        self.assertEqual(one["ulp_distance"], 1)
        self.assertEqual(one["absolute_error"], 2.**-53)

    def test_nonfinite_bits_retained_without_invalid_json(self):
        """Keep raw payloads and mark undefined comparisons as null."""
        rc, out = self.compare_traces([RETURNED, self.number(math.inf)],
                                      [RETURNED, self.number(math.nan)])
        self.assertEqual(rc, 1)
        self.assertIsNone(out["differences"][0]["absolute_error"])

    def test_missing_extra_and_branch_change(self):
        """Report structural and logical changes separately."""
        rc, out = self.compare_traces([RETURNED, BRANCH_FLAG, self.number(2.)],
                                      [RETURNED, BRANCH_FLAG[:-1] + ["0"], self.number(2., 2)])
        self.assertEqual(rc, 1)
        self.assertEqual([d["reason"] for d in out["differences"]], ["value", "missing", "extra"])
        self.assertEqual(out["differences"][0]["field"], "params.branch")

    def test_type_and_mode_changes(self):
        """Check a change in scalar type and an additional candidate mode."""
        as_double = BRANCH_FLAG[:-2] + ["double", "3ff0000000000000"]
        extra = [["crossOff", *row[1:]] for row in (RETURNED, self.number(1.))]
        rc, out = self.compare_traces([RETURNED, BRANCH_FLAG], [RETURNED, as_double, *extra])
        self.assertEqual(rc, 1)
        self.assertEqual([d["reason"] for d in out["differences"]], ["type", "extra", "extra"])

    def test_driver_failure_even_if_both_failed(self):
        """Prevent identical failed captures from counting as a comparison pass."""
        error = ["decoded", "exception", "-", "-", "-", "-", "-"]
        for original in [[error], [RETURNED, self.number(0.)]]:
            rc, out = self.compare_traces(original, [error])
            self.assertEqual((rc, out["status"]), (4, "driver_failed"))

    def test_reject_malformed_traces(self):
        """Reject missing mode declarations, duplicate fields and invalid payloads."""
        for rows in [[], [RETURNED], [BRANCH_FLAG], [RETURNED, BRANCH_FLAG, BRANCH_FLAG],
                     [RETURNED, BRANCH_FLAG[:-1] + ["true"]],
                     [RETURNED, self.number(0.)[:-1] + ["0x00"]],
                     [RETURNED, self.number(0., 0)]]:
            with self.subTest(rows=rows):
                self.assertEqual(self.compare_traces([RETURNED, BRANCH_FLAG], rows)[0], 2)


## @brief Check the tolerance at which two plane integrations agree.
class Agreement(unittest.TestCase):
    ## @brief Accept a difference inside the relative bound and reject one outside it.
    def test_relative_bound(self):
        self.assertTrue(compare.agrees(.25, .25))
        self.assertTrue(compare.agrees(1e-8, 1e-8 * (1 + 9e-7)))
        self.assertTrue(compare.agrees(1e-8, 1e-8 * (1 - 9e-7)))
        self.assertFalse(compare.agrees(1e-8, 1e-8 * (1 + 2e-6)))

    ## @brief Compare a small probability in relative terms at every magnitude.
    def test_small_values_are_not_excused(self):
        self.assertFalse(compare.agrees(4.45e-23, 0.))
        self.assertFalse(compare.agrees(4.45e-23, 4.45e-20))
        self.assertTrue(compare.agrees(6.47e-168, 6.47e-168 * (1 + 4e-9)))
        self.assertFalse(compare.agrees(6.47e-168, 6.47e-168 * (1 + 4e-6)))

    ## @brief Treat only values below the absolute floor as indistinguishable from zero.
    def test_absolute_floor(self):
        self.assertTrue(compare.agrees(5e-301, 0.))
        self.assertTrue(compare.agrees(0., 5e-301))
        self.assertFalse(compare.agrees(2e-300, 0.))

    ## @brief List the worksheet rows whose inclusive decision changes at each cut.
    def test_flips_by_threshold(self):
        pairs = [(2, 1e-8, math.nextafter(1e-8, 0)), (3, 1e-6, 1e-6), (4, 2e-4, 5e-5)]
        self.assertEqual(compare.flips(pairs),
                         {"1e-08": [2], "1e-07": [], "1e-06": [], "1e-04": [4]})


if __name__ == "__main__":
    unittest.main()
