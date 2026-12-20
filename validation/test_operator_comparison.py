## @file test_operator_comparison.py
# @brief Independent roster, tolerance, decision and exact-match tests for the paper figure.
# @author Watson
"""These controls need only Python's standard library."""
import csv
from io import StringIO
import unittest

if __package__:
    from . import operator_comparison as figure
else:
    import operator_comparison as figure


## @brief Build a separate synthetic worksheet with 212 exact matches and three signed cases.
# @return CSV entries independent of the production parser.
def records():
    data = []
    for i in range(2, 55):
        for mode in ("plane", "reduced", "integrated", "selected"):
            high_precision = mode == "plane" or (mode == "selected" and i < 26)
            data.append([str(i), mode, ".25", ".25", "0", "1e-12" if high_precision else "1e-3",
                         "1", "0"])
    for i, delta in enumerate([-.125, 0., .125], start=52):
        data.append([str(i), "correlated", str(1. + delta), "1", str(delta), ".001",
                     "1" if delta == 0. else "0", ""])
    return data


## @brief Stream CSV rows through the same reader as the command line.
# @param data Independent record inventory.
# @return Parsed results keyed by calculation and worksheet row.
def parse(data):
    source = StringIO()
    source.write("row,run,actual,reference,relative,tolerance,passed,threshold_changes\n")
    csv.writer(source).writerows(data)
    source.seek(0)
    return figure.read(source)


## @brief Verify all worksheet and signed-count controls, including falsified summary fields.
class Comparison(unittest.TestCase):
    ## @brief Preserve exact matches with no invented logarithmic floor.
    def test_order_and_zeros(self):
        data = records()
        result = parse(reversed(data))
        self.assertEqual(result, parse(data))
        self.assertEqual(len(result), 215)
        self.assertEqual(sum(x.ratio == 0 for x in result.values()), 213)
        self.assertEqual(result['correlated', 52].relative, -.125)
        self.assertEqual(result['correlated', 54].relative, .125)
        self.assertEqual(result['selected', 25].tolerance, 1.e-12)
        self.assertEqual(result['selected', 26].tolerance, 1.e-3)

    ## @brief A duplicate, extra or missing observation invalidates the entire report.
    def test_roster(self):
        data = records()
        for altered in (data[:-1], data + data[:1], data[1:] + data[-1:], data[1:]):
            with self.assertRaises(ValueError):
                parse(altered)

    ## @brief Perturb one field at a time, retaining the original row count.
    def test_corruption(self):
        for index, column, value in [(0, 0, '55'), (2, 1, 'auto'), (0, 3, '0'),
                                     (0, 2, 'nan'), (0, 4, '1e-16'), (0, 6, '0'),
                                     (3, 5, '.001'), (-1, 4, '-.125'), (0, 7, '1'),
                                     (-2, 6, '0'), (-2, 7, '0'), (-1, 2, 'inf')]:
            data = records()
            data[index][column] = value
            with self.subTest(row=index, column=column), self.assertRaises(ValueError):
                parse(data)

    ## @brief An actual row 52 forced reduction changes three threshold decisions only.
    def test_failed_reduction(self):
        data = records()
        row = next(r for r in data if r[:2] == ['52', 'reduced'])
        row[2:] = ['1.311923640961434e-6', '1.7979607001859226e-11', '72966.31462627472',
                   '.001', '0', '3']
        result = parse(data)
        self.assertGreater(result['reduced', 52].ratio, 7e7)
        self.assertEqual(result['reduced', 52].changes, 3)
        self.assertEqual(result['selected', 52].changes, 0)
        self.assertIn('row 52', figure.caption(result))
        for column, value in ((6, '1'), (7, '0')):
            prior, row[column] = row[column], value
            with self.assertRaisesRegex(ValueError, 'reduced.*52'):
                parse(data)
            row[column] = prior

    ## @brief Do not silently accept a different reference after automatic selection.
    def test_stage_identity(self):
        data = records()
        for i in [2, 26, 52]:
            row = next(r for r in data if r[:2] == [str(i), 'selected'])
            row[2:4] = ('.125', '.125')
            with self.assertRaisesRegex(ValueError, 'selected reference'):
                parse(data)
            row[2:4] = ('.25', '.25')

    ## @brief Keep inclusive cut equality separate from a tolerance miss.
    def test_cut_equality(self):
        data = records()
        data[0][2:] = ['1e-8', '5e-9', '1', '1e-12', '0', '1']
        data[3][2:] = data[0][2:]
        self.assertEqual(parse(data)['plane', 2].changes, 1)
