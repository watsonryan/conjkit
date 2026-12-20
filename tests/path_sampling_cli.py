## @file path_sampling_cli.py
# @brief Check trajectory sampling against a curved miss and an analytic normal integral.
# @author Watson
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


## @brief Run the fixed-size independent study.
# @param root Temporary input directory.
# @param args Additional selection arguments.
# @param code Expected process status.
# @return Parsed report or None for invalid inputs.
def run(root, *args, code=0):
    command = [sys.argv[1], "pc", root/"a.csv", root/"b.csv", "--primary-radius-m", "2",
               "--secondary-radius-m", "3", "--method", "trajectory_mc", "--json",
               "--seed", "17", *map(str, args)]
    p = subprocess.run(command, capture_output=True, text=True)
    assert p.returncode == code, (p.returncode, p.stdout, p.stderr)
    if code != 2:
        return json.loads(p.stdout)


## @brief Create two paths with identical initial states and different accelerations.
# @param root Working directory.
def check(root):
    header = "t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
    modes = root/"modes.yaml"
    factors = ["--factors", modes]
    t_grid = range(0, 101, 10)
    # The 12-column factor realizes exactly the original diagonal marginals.
    # Each axis has displacement sigma 0.1 m and rate sigma 1e-5 m/s. The
    # harmonic phase ties each velocity to the derivative of its displacement.
    entries = []
    for mode in range(12):
        entries.append(f"  - {{primary: a{mode}.csv, secondary: b{mode}.csv}}\n")
        for role, name in enumerate(("a", "b")):
            rows = []
            for t in t_grid:
                v = [0.] * 6
                if role == mode // 6:
                    phase, axis = 1e-4*t, mode % 3
                    c, s = math.cos(phase), math.sin(phase)
                    v[axis], v[axis+3] = ((.1*c, -1e-5*s) if mode % 6 < 3
                                          else (.1*s, 1e-5*c))
                rows.append(f"{t}," + ",".join(map(str, v)) + "\n")
            (root/f"{name}{mode}.csv").write_text(header + "".join(rows))
    modes.write_text("modes:\n" + "".join(entries))
    columns = ",".join(f"c{i}{j}" for i in range(1, 7) for j in range(1, i+1))
    covariance = ",".join(("0.01" if i <= 3 else "1e-10") if i == j else "0"
                          for i in range(1, 7) for j in range(1, i+1))
    for name, acc in [("a", 0), ("b", 0), ("b", 0.008)]:
        rows = []
        for t in t_grid:
            r = 7e6
            w = math.sqrt(3.986004418e14/r**3)
            x, y = r*math.cos(w*t), r*math.sin(w*t)
            z, vz = (3*(t-50), 3) if name == "b" else (0, 0)
            rows.append(f"{t},{x},{y+0.5*acc*t*t},{z},{-w*y},{w*x+acc*t},{vz},{covariance}\n")
        (root/f"{name}.csv").write_text(header.rstrip() + "," + columns + "\n" + "".join(rows))
        if name == "b":
            result = run(root, *factors, "--trials", 128)
            assert result["complete"] and result["hits"] == (0 if acc else 128)
            assert result["time_basis"] == "elapsed" and not result["embedded_covariance_used"]
            assert result["interval"][1] > 0 and result["interval"][0] < 1

    run(root, code=2)
    run(root, *factors, "--independent", code=2)
    incomplete = run(root, *factors, "--max-gap-s", 9, code=4)
    assert not incomplete["complete"] and incomplete["fraction"] is None
    assert incomplete["failed"] == incomplete["trials"]
    assert run(root, *factors, "--start", -1, code=4)["fraction"] is None
    assert run(root, *factors, "--start", 101, code=4)["reason"] == "incomplete_coverage"
    # Common, time-varying displacements cancel on unequal grids. The residual
    # is one 5 m normal draw held constant across all epochs, P = erf(1/sqrt(2)).
    for name, grid in [("a", (0, 4, 10)), ("b", (0, 3, 7, 10))]:
        (root/f"{name}.csv").write_text(header + "".join(
            f"{t},7000000,{t*7500},{100*(t-5) if name == 'b' else 0},0,7500,{100 if name == 'b' else 0}\n"
            for t in grid))
        (root/f"{name}1.csv").write_text(header + "".join(
            f"{t},{1000*t*t},0,0,{2000*t},0,0\n" for t in grid))
        (root/f"{name}2.csv").write_text(header + "".join(
            f"{t},{5 if name == 'b' else 0},0,0,0,0,0\n" for t in grid))
    modes.write_text("modes:\n" + entries[1] + entries[2])
    result = run(root, *factors, "--trials", 4096, "--start", 4.5, "--stop", 5.5)
    assert abs(result["fraction"] - math.erf(1/math.sqrt(2))) < .03, result
    config = root/"options.yaml"
    config.write_text("pc: {factors: modes.yaml, trials: 4096}\n")
    assert result["hits"] == run(root, "--config", config)["hits"]
    (root/"a2.csv").write_text(header + "0,0,0,0,0,0,0\n10,0,0,0,0,0,0\n")
    run(root, *factors, code=2)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        check(Path(directory))
