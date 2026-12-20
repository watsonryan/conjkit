## @file test_hall_branch.py
# @brief Exercise default Hall reference branch boundaries without invoking a substitute solver.
# @author Watson
import math
import unittest

if __package__:
    from . import hall_branch as hall
else:
    import hall_branch as hall


## @brief Known branch decisions for explicitly supplied node counts and convergence.
class HallBranch(unittest.TestCase):
    ## @brief Compare adjacent representable cut values and the sparse-node boundary.
    def test_branches(self):
        for mass, expected in [(math.nextafter(5e-5, 0.), 20), (5e-5, 25),
                               (math.nextafter(5e-5, 1.), 25)]:
            self.assertEqual(hall.reduction(mass, 146, False, mass, mass, 5810, True)["code"],
                             expected)
        for mass in (math.nextafter(1e-300, 0.), 1e-300):
            self.assertEqual(hall.reduction(mass, None, None, None, None, 5810, True)["code"], 20)
        mass = math.nextafter(1e-300, 1.)
        self.assertEqual(hall.reduction(mass, 145, True, mass, mass, 5810, True)["code"], 26)
        mass = 100*2.**-24
        boundary = 101*2.**-24
        for plane, expected in [(math.nextafter(boundary, 0.), 20), (boundary, 20),
                                (math.nextafter(boundary, 1.), 25)]:
            self.assertEqual(hall.reduction(mass, 146, False, plane, mass, 5810, True)["code"],
                             expected)
        for refined, expected in [(math.nextafter(1., 0.), 25), (1., 25),
                                  (math.nextafter(1., 2.), 26)]:
            self.assertEqual(hall.reduction(mass, 145, False, mass, refined, 5810, True)["code"],
                             expected)

    ## @brief Keep failed, unknown and incompatible rules distinct.
    def test_missing(self):
        self.assertIsNone(hall.captured(lambda name: None)["code"])
        self.assertEqual(hall.reduction(None, None, None, None, None, None, False)["code"], 0)
        for nodes in (50, None):
            self.assertIsNone(hall.reduction(1e-7, 47, False, 1e-7, 1e-7, nodes, True)["code"])
        self.assertIsNone(hall.reduction(1e-7, 1, None, 1e-7, 1e-7, 5810, True)["code"])
        for n in (1.5, 5811, float("nan")):
            with self.assertRaises(ValueError):
                hall.reduction(1e-7, n, False, 1e-7, 1e-7, 5810, True)
