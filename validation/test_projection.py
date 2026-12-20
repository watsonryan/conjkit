## @file test_projection.py
# @brief Verify Decimal encounter planes against hand calculations and geometric invariants.
# @author Watson
"""Offline synthetic checks for the independent input projection."""

from decimal import Decimal, Inexact, localcontext
import math
import unittest

if __package__:
    from .projection import project
else:
    from projection import project


## @brief Build a binary64 record with two different, axis-aligned RTN frames.
# @return Radius in meters and two states and correlated position blocks in SI.
def aligned():
    return list(map(float, [
        1.25,
        4, 0, 0, 0, 0, -2, 4, 1, 9, 2, 3, 16,
        0, 3, 0, 0, 0, 1, 25, 4, 36, 5, -6, 49,
    ]))


## @brief Form quantities invariant under any orthogonal change of the plane axes.
# @param plane Signed means, symmetric covariance and radius from project().
# @return Squared miss, trace, determinant, mean quadratic form and radius.
def invariants(plane):
    x, y, a, b, c, radius = plane
    return (x*x + y*y, a + c, a*c - b*b, a*x*x + 2*b*x*y + c*y*y, radius)


## @brief Check the plane independently of any probability algorithm.
class Projection(unittest.TestCase):
    ## @brief Project the primary's X,−Z,Y frame and the secondary's Y,Z,X frame.
    def test_correlated_blocks(self):
        row = aligned()
        # X selects primary R and secondary N. Y selects primary N and secondary R.
        plane = project(row)
        self.assertTrue(all(isinstance(x, Decimal) for x in plane))
        self.assertEqual(plane, (-4, 3, 4 + 49, 2 + 5, 16 + 25, Decimal("1.25")))
        swapped = row[:1] + row[13:] + row[1:13]
        self.assertEqual(project(swapped), (4, 3, 53, -7, 41, Decimal("1.25")))

    ## @brief Resolve transverse correlations and the sign change in the orbit normal.
    def test_transverse_terms(self):
        row = aligned()
        row[4:7] = [0., 3., 0.]
        row[16:19] = [0., 3., 1.]
        # The primary's transverse axis now points along Y.
        self.assertEqual(project(row), (-4, 3, 53, 1 + 5, 9 + 25, Decimal("1.25")))
        row[1:7] = [0., 0., -2., 1., 0., -2.]
        row[13:19] = [0., 0., 3., 1., 0., 4.]
        # Both transverse axes point along X while the normals are opposite.
        self.assertEqual(project(row), (0, 0, 9 + 36, -3 - 6, 16 + 49, Decimal("1.25")))

    ## @brief Confirm exact conversion of binary64 fractions under a hostile caller context.
    def test_exact_ingress(self):
        row = aligned()
        row[0], row[14] = 0.2, 0.1
        with localcontext() as ctx:
            ctx.prec = 7
            ctx.traps[Inexact] = True
            plane = project(row)
            self.assertEqual(plane[1], Decimal.from_float(0.1))
            self.assertNotEqual(plane[1], Decimal("0.1"))
            self.assertEqual(plane[5], Decimal.from_float(0.2))
            self.assertEqual(ctx.prec, 7)
            self.assertTrue(ctx.traps[Inexact])

    ## @brief Test a known 3-4-5 direction and invariance to an along-track separation.
    def test_parallel_displacement(self):
        # The normal is (3/5,4/5,0). The two reflected axes give projected means 1 and -7.
        for shift in (0, 10**9, -10**9):
            row = list(map(float, [
                7,
                1, 0, 0, 0, 0, -1, 1, 0, 1, 0, 0, 1,
                5 + 3*shift, -3 + 4*shift, 5, 3, 4, -1, 2, 0, 2, 0, 0, 2,
            ]))
            for value, expected in zip(project(row), (1, -7, 3, 0, 3, 7)):
                self.assertLess(abs(value - expected), Decimal("1e-130"))

    ## @brief Rotate all Cartesian vectors cyclically and exchange the two correlated bodies.
    def test_frame_invariants(self):
        row = aligned()
        row[1:7] = [7., -2., 11., 4., 1., -9.]
        row[13:19] = [-3., 5., 4., 12., -3., 2.]
        rotated = row.copy()
        for i in (1, 4, 13, 16):
            rotated[i:i+3] = [row[i+1], row[i+2], row[i]]
        with localcontext() as ctx:
            ctx.prec = 150
            base = invariants(project(row))
            for other in (rotated, row[:1] + row[13:] + row[1:13]):
                for actual, expected in zip(invariants(project(other)), base):
                    self.assertLess(abs(actual - expected), Decimal("1e-130"))

    ## @brief The plane still exists when the positions coincide and speeds differ.
    def test_zero_miss(self):
        row = aligned()
        row[13:16] = row[1:4]
        self.assertEqual(project(row)[:2], (0, 0))

    ## @brief Reject malformed inputs, undefined RTN frames and zero relative velocity.
    def test_invalid_geometry(self):
        row = aligned()
        for invalid in (row[:-1], row + [1.]):
            with self.assertRaises(ValueError):
                project(invalid)
        for start, fields in [
            (0, [0.]), (0, [-1.]), (0, ["1.25"]), (2, [math.inf]), (22, [math.nan]),
            (1, [0., 0., 0.]), (4, [2., 0., 0.]), (16, [0., 0., 0.]), (16, row[4:7]),
        ]:
            with self.subTest(index=start, values=fields), self.assertRaises(ValueError):
                invalid = row.copy()
                invalid[start:start+len(fields)] = fields
                project(invalid)

    ## @brief A valid combined block cannot rescue a singular or indefinite marginal.
    def test_bad_covariance(self):
        for start in (7, 19):
            # The final case has two identical rows. Rounding the cubic terms
            # of its determinant independently can leave a positive residual.
            for block in [(0, 0, 1, 0, 0, 1), (1, 1, 1, 0, 0, 1),
                          (1, 0, 1, 0, 2, 1), (.3, .1, .2, .3, .1, .3)]:
                with self.subTest(index=start, block=block), self.assertRaises(ValueError):
                    row = aligned()
                    row[start:start+6] = map(float, block)
                    project(row)


if __name__ == "__main__":
    unittest.main()
