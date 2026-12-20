## @file screen_extra.py
# @brief Check optional SP3 and SPK conversion with synthetic, locally generated tracks.
# @author Watson
import contextlib
import csv
import io
from pathlib import Path
import sys
import tempfile
import unittest

import erfa
import numpy as np
import spiceypy as spice

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from apps.conjkit import screen_extra


## @brief Two observed SP3 epochs. GPS 00:00:18 on 2024-01-01 is UTC midnight.
SP3 = """#cV2024  1  1  0  0 18.00000000       2 ORBIT IGS20 HLM  IGS
## 2295  86418.00000000    10.00000000 60310 0.0000000000000
+    1   G01
%c G  cc GPS ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc
*  2024  1  1  0  0 18.00000000
PG01  10000.000000  15000.000000  20000.000000      1.000000
VG01  10000.000000  15000.000000  20000.000000      1.000000
*  2024  1  1  0  0 28.00000000
PG01  10010.000000  15015.000000  20020.000000      1.000000
VG01  10000.000000  15000.000000  20000.000000      1.000000
EOF
"""


## @brief Direct IAU 2006/2000A rotation using pinned IERS C04 at MJD 60309, 60310 and 60311.
# @param dt Seconds from MJD 60310 UTC, within one day either side.
def rotation(dt):
    samples = [[.138973, .201952, .0089356], [.136896, .202197, .0087572],
               [.134905, .202578, .0084757]]
    x, y, dut1 = [np.interp(dt, [-86400, 0, 86400], col) for col in zip(*samples)]
    return erfa.c2t06a(2460310.5, (69.184 + dt) / 86400, 2460310.5, (dut1 + dt) / 86400,
                       x * erfa.DAS2R, y * erfa.DAS2R).T


## @brief Independently check axes, units and clocks and preserve failures as unavailable.
class Conversion(unittest.TestCase):
    ## @brief Create isolated inputs and a fresh CSV path.
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        root = Path(workspace.name)
        ## @brief Synthetic terrestrial orbit file.
        self.source = root / "orbits.sp3"
        ## @brief Fresh output path for the chosen converter.
        self.csv = root / "out.csv"
        ## @brief Synthetic type 9 kernel.
        self.spk = root / "orbit.bsp"
        ## @brief Select a single observed satellite from the orbit file.
        self.igs = ["sp3", str(self.source), "--satellite", "G01", "--assume-itrs"]
        ## @brief Select three epochs beginning at J2000 TT noon.
        self.naif = ["spk", str(self.spk), "--target", "-123", "--assume-gcrf",
                     "--start-tai", "2000-01-01T11:59:27.816", "--stop-tai",
                     "2000-01-01T11:59:37.816", "--step-s", "5"]

    ## @brief Exercise the command parser and read back exact timestamps and decimal SI states.
    # @param args Input selection without the output option.
    def convert(self, args):
        with contextlib.redirect_stderr(io.StringIO()):
            screen_extra.main([*args, "--out", str(self.csv)])
        with self.csv.open() as data:
            header, *rows = csv.reader(data)
        fields = ["tai_ns", "x_m", "y_m", "z_m", "vx_mps", "vy_mps", "vz_mps"]
        self.assertEqual(header, fields[:len(rows[0])])
        return [int(r[0]) for r in rows], np.array([r[1:] for r in rows], dtype=float)

    ## @brief Include the rotating-axis contribution as a differential of the rotation matrix.
    def test_sp3(self):
        self.source.write_text(SP3)
        times, states = self.convert(self.igs)
        self.assertEqual(times, [1704067237000000000, 1704067247000000000])
        pos, vel = np.array([1e7, 1.5e7, 2e7]), np.array([1000., 1500., 2000.])
        expected = rotation(0) @ vel + (rotation(.5) - rotation(-.5)) @ pos
        np.testing.assert_allclose(states[0, :3], rotation(0) @ pos, atol=1e-6, rtol=0)
        np.testing.assert_allclose(states[0, 3:], expected, atol=1e-6, rtol=0)

    ## @brief Keep fractional TAI times and preserve the absence of velocity.
    def test_positions_only(self):
        data = "\n".join(row for row in SP3.splitlines() if not row.startswith("VG"))
        self.source.write_text(data.replace("#cV", "#dP").replace("GPS", "TAI")
                               .replace("18.00000000", "37.00000001")
                               .replace("28.00000000", "47.00000001"))
        times, states = self.convert(self.igs)
        self.assertEqual(times[0], 1704067237000000010)
        self.assertEqual(states.shape, (2, 3))

    ## @brief Fail without publishing a misleading trajectory when assumptions break.
    def test_sp3_rejections(self):
        for before, after in (("IGS20", "GCRF "), ("GPS", "UTC"), ("2024", "2032"),
                              ("PG01", "PG02"), (" 10000.", "     0."),
                              ("28.00000000", "29.00000000"), ("EOF", ""),
                              ("1.000000", "1.000000" + " " * 18 + "M")):
            with self.subTest(replacement=after):
                self.source.write_text(SP3.replace(before, after))
                with self.assertRaises(SystemExit):
                    self.convert(self.igs)
                self.assertFalse(self.csv.exists())

    ## @brief Create a type 9 linear orbit, X = 7000 km + (1 km/s) ET.
    # @param spans Segment boundaries in seconds past J2000 TDB.
    # @param center NAIF reference body identifier.
    def kernel(self, spans, center=399):
        handle = spice.spkopn(str(self.spk), "conjkit", 0)
        try:
            for a, b in spans:
                states = [[7000.+t, 5., 6., 1., 0., 0.] for t in [a, b]]
                spice.spkw09(handle, -123, center, "J2000", a, b, "test",
                              1, 2, states, [a, b])
        finally:
            spice.spkcls(handle)

    ## @brief TT noon at J2000 is 32.184 s after TAI, with TDB approximately 99 μs behind TT.
    def test_spk(self):
        self.kernel([(-100., 100.)])
        times, states = self.convert(self.naif)
        self.assertEqual(times, [946727967816000000 + j*5_000_000_000 for j in range(3)])
        np.testing.assert_allclose(states[:, 0], 6999999.901 + np.arange(3)*5000, atol=.001, rtol=0)
        np.testing.assert_allclose(states[0, 1:], [5000, 6000, 1000, 0, 0], atol=1e-6, rtol=0)
        previous = self.csv.read_bytes()
        with self.assertRaises(SystemExit):
            self.convert(self.naif)
        self.assertEqual(self.csv.read_bytes(), previous)

    ## @brief Reject a gap that no requested sample touches, and a nongeocentric segment.
    def test_spk_gap_and_center(self):
        for spans, center in [([(-100., 1.), (2., 100.)], 399), ([(-100., 100.)], 0)]:
            self.kernel(spans, center)
            with self.assertRaises(SystemExit):
                self.convert(self.naif)
            self.assertFalse(self.csv.exists())
            self.spk.unlink()


if __name__ == "__main__":
    unittest.main()
