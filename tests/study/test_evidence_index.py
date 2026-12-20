## @file test_evidence_index.py
# @brief Exercise ledger integrity and missing or failed subcases without private inputs.
# @author Watson
"""Check the frozen inventory and adversarial edits with public inputs only."""
from pathlib import Path
import unittest

import evidence_index


## @brief Check the archived claims and portable rerun reader independently.
class EvidenceIndex(unittest.TestCase):
    ## @brief Use the public acceptance plan and register verbatim.
    def setUp(self):
        docs = Path(__file__).resolve().parents[2] / "docs"
        ## @brief Required acceptance IDs in plan order.
        self.plan = (docs / "Conjkit_Implementation_Plan_141560e.md").read_text(encoding="utf-8")
        ## @brief Full public record of runs and artifact identities.
        self.ledger = (docs / "verification/141560e.md").read_text(encoding="utf-8")
        ## @brief Unsuccessful runtime comparison used for mutation checks.
        self.row = next(row for row in self.ledger.splitlines()
                        if row.startswith("| `parity.runtime` | Workbook matches"))

    ## @brief Preserve external failures and shell alternation inside a table cell.
    def test_roster(self):
        result = evidence_index.export(self.plan, self.ledger)
        self.assertFalse(result["files_checked"])
        self.assertEqual(result["statuses"], {"PASS": 56, "FAIL": 2})
        self.assertEqual([c["id"] for c in result["cases"] if c["status"] == "FAIL"],
                         ["parity.runtime", "mc.row45"])
        self.assertIn("transition|orbital_rescreen", result["runs"]["P"]["command"])

    ## @brief Refuse dropped, repeated, relabeled and unbound evidence.
    def test_changed_rows(self):
        for altered in ("", self.row + "\n" + self.row, self.row.replace("FAIL", "PASS"),
                        self.row.replace("JN |", "UNKNOWN |")):
            with self.subTest(row=altered), self.assertRaises(ValueError):
                evidence_index.export(self.plan, self.ledger.replace(self.row, altered))

    ## @brief Reject an invalid inventory record even when the run has other valid files.
    def test_bad_artifact(self):
        for bad in ("../other.xml", "final.xml", "two files.xml"):
            with self.subTest(path=bad), self.assertRaises(ValueError):
                evidence_index.export(self.plan, self.ledger.replace("T/qa/full.xml", "T/qa/" + bad))

    ## @brief Require both dedicated CTest results and their named subcases.
    def test_rerun(self):
        groups = [dict(id=name, runs=["JT"]) for name in ("one", "two")]
        row = b'{"id":"two","checks":3,"failures":0}'
        envelope = (b'<testsuite tests="1"><testcase name="one" status="run">'
                    b'<system-out>%s</system-out></testcase></testsuite>')
        result = evidence_index.host_results(envelope % row, groups)
        self.assertEqual(result["cases"], {"one": "one", "two": "one"})
        for altered in (b"", row + b"\n" + row, row.replace(b":3", b":0"), row.replace(b":0", b":1")):
            with self.subTest(row=altered), self.assertRaises(ValueError):
                evidence_index.host_results(envelope % altered, groups)
        with self.assertRaises(ValueError):
            evidence_index.host_results((envelope % row).replace(b'"run"', b'"notrun"'), groups)


if __name__ == "__main__":
    unittest.main()
