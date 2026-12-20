## @file test_moments.py
# @brief Test the Cartesian disk series against independent Gaussian integrals.
# @author Watson
"""Offline tests of the Decimal disk oracle on synthetic projected Gaussians."""

from decimal import Decimal, Inexact, ROUND_DOWN, localcontext
import unittest

if __package__:
    from .moments import disk
else:
    from moments import disk


## @brief Compare projected Gaussian disks to analytic and independent series results.
class DiskTests(unittest.TestCase):
    """Exercise precision, orientation, tails, convergence and invalid inputs."""

    ## @brief Compare a disk mass to an independent expectation using relative error.
    # @param actual Result from the Cartesian series.
    # @param expected Reference probability.
    def check_mass(self, actual, expected):
        """Require at least 53 matching significant digits up to rounding."""
        self.assertIsInstance(actual, Decimal)
        with localcontext() as ctx:
            ctx.prec = 90
            self.assertLess(abs(actual / expected - 1), Decimal("1e-53"))

    ## @brief Check the centered isotropic Rayleigh CDF over a range of radii.
    def test_isotropic(self):
        """Use an exact binary64 input and cases with substantial series cancellation."""
        with localcontext() as ctx:
            ctx.prec = 115
            for radius in (Decimal.from_float(.1), Decimal("1e-18"), Decimal(1), Decimal(6)):
                with self.subTest(radius=radius):
                    expected = 1 - (-radius * radius / 2).exp()
                    value = disk(Decimal(0), Decimal(0), Decimal(1), Decimal(0), Decimal(1), radius)
                    self.check_mass(value, expected)

    ## @brief Check displaced isotropic profiles against Poisson mixtures.
    def test_displaced(self):
        """Use independent Poisson-weighted incomplete gamma integrals for two tails."""
        # For lambda = distance^2/2 and t = radius^2/2 the reference series is
        # exp(-lambda-t) sum_k lambda^k / k! sum_{j>k} t^j / j!.
        for mean, radius, expected in (
                ("4", "0.5", "0.000062176091333292318985299209972072197223649327963426832173782"),
                ("27", "0.2", "1.28630117620078119984424054918648859090414215813660775856e-159")):
            with self.subTest(mean=mean):
                value = disk(*map(Decimal, (mean, "0", "1", "0", "1", radius)))
                self.check_mass(value, Decimal(expected))

    ## @brief Verify centered unequal variances against an angular Bessel expansion.
    def test_anisotropic(self):
        """Both inputs share eigenvalues one and four, with a 3-4-5 rotation."""
        # Angular averaging gives integral_0^1 exp(-5t/4) I0(3t/4) dt.
        # Termwise integration gives the rational series sum_{j,k}
        # (3/8)^(2j) (-5/4)^k / ((j!)^2 k! (2j+k+1)).
        expected = Decimal("0.59009532940460653167008178105429935882831584196159545372161022627")
        for xx, xy, yy in (("1", "0", "4"), ("2.92", "-1.44", "2.08")):
            value = disk(*map(Decimal, ("0", "0", xx, xy, yy, "2")))
            self.check_mass(value, expected)

    ## @brief Preserve probability under an exact rotation of mean and covariance.
    def test_correlated_rotation_and_scaling(self):
        """Exercise off-diagonal terms, the cross term and changes of length units."""
        original = disk(*map(Decimal, ("3", "-1", "4", ".5", "1", "1.5")))
        self.assertLess(abs(original - Decimal(".09191080184716927415")), Decimal("5e-21"))
        # Rotate by the orthogonal matrix with first column (3/5,4/5).
        for scale in (Decimal("1e-100"), Decimal(1), Decimal("1e100")):
            rotated = disk(Decimal("2.6") * scale, Decimal("1.8") * scale,
                           Decimal("1.6") * scale**2, Decimal("1.3") * scale**2,
                           Decimal("3.4") * scale**2, Decimal("1.5") * scale)
            self.check_mass(rotated, original)

    ## @brief Ensure caller precision, rounding, flags and traps remain independent.
    def test_decimal_context(self):
        """Resolve mass below binary64 range under a deliberately hostile caller context."""
        params = tuple(map(Decimal, ("0", "0", "1", "0", "1", "1e-180")))
        with localcontext() as ctx:
            ctx.prec = 5
            ctx.rounding = ROUND_DOWN
            ctx.Emin = -50
            ctx.traps[Inexact] = True
            ctx.clear_flags()
            tiny = disk(*params)
            regular = disk(*params[:-1], Decimal(1))
            self.assertEqual(ctx.prec, 5)
            self.assertEqual(ctx.rounding, ROUND_DOWN)
            self.assertFalse(any(ctx.flags.values()))
        self.check_mass(tiny, Decimal("5e-361"))
        expected = Decimal(".39346934028736657639620046500881954655808186451281304431710784")
        self.check_mass(regular, expected)

    ## @brief Require explicit failures for malformed inputs and unusable covariance.
    def test_invalid(self):
        """Reject bad types, nonfinite entries, invalid radius and nonpositive covariance."""
        unit = list(map(Decimal, ("0", "0", "1", "0", "1", "1")))
        for bad in (0.0, 1, "1", Decimal("NaN"), Decimal("sNaN"), Decimal("Infinity")):
            for i in range(len(unit)):
                values = unit.copy()
                values[i] = bad
                with self.subTest(i=i, bad=bad), self.assertRaises(ValueError):
                    disk(*values)
        for xx, xy, yy, radius in ((1, 0, 1, 0), (1, 0, 1, -1), (0, 0, 1, 1),
                                   (-1, 0, -1, 1), (1, 0, -1, 1), (1, 2, 4, 1), (1, 2, 1, 1)):
            with self.assertRaises(ValueError):
                disk(*map(Decimal, (0, 0, xx, xy, yy, radius)))

    ## @brief Reject studies that cannot support the requested numerical precision.
    def test_limits(self):
        """Exercise degree exhaustion, precision disagreement and exponential underflow."""
        for inputs in (("0", "0", "1", "0", "1", "100"),
                       ("0", "0", "1", "0." + "9" * 50, "1", "1e-25"),
                       ("1e6", "0", "1", "0", "1", "1e-6")):
            with self.subTest(inputs=inputs), self.assertRaises(ValueError):
                disk(*map(Decimal, inputs))


if __name__ == "__main__":
    unittest.main()
