"""@file plane_edges.py
@brief Score centered Gaussian disk masses at exact binary64 radii.
@author Watson
"""
from decimal import Decimal as D, localcontext
import math
import subprocess
import sys


## @brief Generate the frozen roster without consulting a native calculation.
# @return Binary64 cut, transmitted radius and exact-input Decimal mass.
def roster():
    for token in ("1e-8", "1e-7", "1e-6", "1e-4"):
        radius = float(10 * (-2 * (1 - D(token)).ln()).sqrt())
        for _ in range(4):
            radius = math.nextafter(radius, 0.)
        for _ in range(9):
            yield float(token), radius, 1 - (-D(radius) ** 2 / 200).exp()
            radius = math.nextafter(radius, math.inf)


## @brief Preserve disagreements on either side of each comparison separately from the math gate.
# @param binary Test driver using the three native circular methods.
# @return Nonzero on a numerical failure.
def verify(binary):
    points = tuple(roster())
    native = subprocess.run([binary, "--edges"], check=True, capture_output=True, text=True,
                            input="".join(repr(r) + "\n" for _, r, _ in points))
    lines = native.stdout.splitlines()
    if len(lines) != 36:
        raise ValueError("Expected 36 radii")
    issues = exact = rounded = disagreements = 0
    worst = D(0)
    for (cut, radius, reference), line in zip(points, lines):
        transmitted, *methods = map(float, line.split())
        if transmitted != radius or len(methods) != 3:
            raise ValueError("Numerical roster mismatch")
        split = min(methods) < cut <= max(methods)
        disagreements += split
        for method, point in zip(("disk", "elrod", "foster"), methods):
            error = abs(D(point) / reference - 1)
            worst = max(worst, error)
            raw_flip = (point >= cut) != (reference >= D(cut))
            binary_flip = (point >= cut) != (float(reference) >= cut)
            issues += error > D("1e-12")
            exact += raw_flip
            rounded += binary_flip
            print(cut, radius, reference, method, point, error, raw_flip, binary_flip, split)
    print("plane_boundary pass", 108 - issues, "/108 max_relative", worst,
          "exact_flips", exact, "rounded_flips", rounded, "disagreements", disagreements)
    return int(issues > 0)


## @brief Isolate decimal precision from the environment running this check.
def main():
    with localcontext() as context:
        context.prec = 110
        sys.exit(verify(sys.argv[1]))


if __name__ == "__main__":
    main()
