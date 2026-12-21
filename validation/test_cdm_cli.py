## @file test_cdm_cli.py
# @brief Check the workbook side of the public replay with a synthetic workbook and synthetic rows.
# @author Watson
"""No CLI, network access or reference data is needed for these tests."""

import math
import unittest

if __package__:
    from . import cdm_cli, test_release
else:
    import cdm_cli
    import test_release

## @brief Message identifiers named by the synthetic workbook.
IDS = {f"case{n}" for n in range(2, 55)}


## @brief Build the part of one replay record that the workbook summary reads.
# @param n Worksheet row.
# @param expected Published probability.
# @param actual Local probability, or None for an excluded encounter.
# @return Record with the workbook comparison fields filled in.
def row(n, expected, actual):
    return dict(sheet_row=n, workbook_pc=expected, local_pc=actual,
                **cdm_cli.against_workbook(actual, expected))


## @brief Check the published values, the comparison of one estimate and the summary.
class Workbook(unittest.TestCase):
    ## @brief Read each row's number, radius and adjusted probability by message.
    def test_published_values_by_message(self):
        table = cdm_cli.published(test_release.workbook(), IDS)
        self.assertEqual(table.keys(), IDS)
        self.assertEqual((table["case2"], table["case54"]), ((2, 10., .5), (54, 10., .5)))

    ## @brief Reject rows for other messages, a missing value and a nonpositive probability.
    def test_published_values_must_match_the_messages(self):
        with self.assertRaisesRegex(ValueError, "do not match"):
            cdm_cli.published(test_release.workbook(), IDS - {"case2"} | {"other"})
        with self.assertRaisesRegex(ValueError, "incomplete"):
            cdm_cli.published(test_release.workbook(""), IDS)
        with self.assertRaisesRegex(ValueError, "positive"):
            cdm_cli.published(test_release.workbook('<c r="J2"><v>0</v></c>'), IDS)

    ## @brief Score one estimate at both tolerances and leave an excluded encounter unscored.
    def test_one_estimate_against_the_workbook(self):
        near = cdm_cli.against_workbook(1e-8 * (1 + 1e-8), 1e-8)
        self.assertAlmostEqual(near["workbook_relative_difference"], 1e-8, delta=1e-15)
        self.assertEqual((near["workbook_within_1e_12"], near["workbook_agrees"]), (False, True))
        far = cdm_cli.against_workbook(1e-8 * (1 + 1e-5), 1e-8)
        self.assertEqual((far["workbook_within_1e_12"], far["workbook_agrees"]), (False, False))
        self.assertEqual(cdm_cli.against_workbook(.5, .5), dict(
            workbook_relative_difference=0., workbook_within_1e_12=True, workbook_agrees=True))
        self.assertEqual(set(cdm_cli.against_workbook(None, .5).values()), {None})

    ## @brief Count agreement at both tolerances with the largest and median differences.
    def test_summary_over_eligible_rows(self):
        rows = [row(2, .5, .5), row(3, 1e-8, 1e-8 * (1 + 1e-8)), row(4, 1e-5, None),
                row(5, 2e-7, 2e-7 * (1 + 4e-10))]
        summary = cdm_cli.workbook_summary(rows)
        counts = ("compared", "agree", "within_1e_12", "max_sheet_row", "decision_flips",
                  "relative_tolerance", "absolute_tolerance")
        self.assertEqual({k: summary[k] for k in counts}, dict(
            compared=3, agree=3, within_1e_12=1, max_sheet_row=3, decision_flips=0,
            relative_tolerance=1e-6, absolute_tolerance=1e-300))
        self.assertEqual(summary["max_relative_difference"],
                         rows[1]["workbook_relative_difference"])
        self.assertEqual(summary["median_relative_difference"],
                         rows[3]["workbook_relative_difference"])

    ## @brief Count a row outside the tolerance and a changed threshold decision separately.
    def test_summary_counts_disagreement_and_flips(self):
        rows = [row(2, .5, .5), row(6, 1e-6, math.nextafter(1e-6, 0)),
                row(7, 1e-4, 1e-4 * (1 + 1e-5))]
        summary = cdm_cli.workbook_summary(rows)
        self.assertEqual((summary["compared"], summary["agree"], summary["decision_flips"]),
                         (3, 2, 1))
        self.assertEqual(summary["max_sheet_row"], 7)


if __name__ == "__main__":
    unittest.main()
