## @file geometry_cli.py
# @brief Check trajectory inspection, time windows and nominal closest approaches.
# @author Watson
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

## @brief Bundled synthetic trajectories and matching covariance files.
EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "screen"
## @brief Shared elapsed times.
CSV = [EXAMPLES / "A.csv", EXAMPLES / "B.csv"]
## @brief Same trajectories with absolute UTC epochs.
OEM = [EXAMPLES / "A.oem", EXAMPLES / "B.oem"]


## @brief Check the process status as well as the requested output format.
# @param args Command and argument tokens.
# @param code Expected exit status.
# @param human Request human-readable output.
# @return Standard output text or a parsed JSON record.
def run(*args, code=0, human=False):
    command = [sys.argv[1], *map(str, args)]
    if not human:
        command.append("--json")
    result = subprocess.run(command, text=True, capture_output=True, check=False)
    assert result.returncode == code, (args, result.returncode, result.stderr, result.stdout)
    return result.stdout if human else json.loads(result.stdout or result.stderr)


## @brief Keep original sampling and covariance counts distinct from the merged grid.
def inspect():
    summary = run("inspect", OEM[0])
    assert summary["id"] == "2025-001A" and summary["format"] == "OEM"
    assert summary["frame"] == "GCRF" and summary["time_basis"] == "TAI_1970"
    assert summary["samples"] == 3 and summary["covariances"] == 2
    assert summary["min_step_s"] == 4 and summary["max_step_s"] == 6
    assert summary["begin_utc"] == "2025-01-01T00:00:00.000000000Z"
    assert summary["complete"] and not summary["gaps"]
    csv = run("inspect", CSV[1], "--frame", "EME2000")
    assert csv["frame"] == "EME2000" and csv["time_basis"] == "elapsed"
    assert csv["covariances"] == 0 and csv["samples"] == 4
    sidecar = run("inspect", CSV[0], "--covariance", EXAMPLES / "A_cov.csv")
    assert sidecar["covariances"] == 2
    assert "2025-001A" in run("inspect", OEM[0], human=True)
    for command in ("inspect", "closest"):
        assert "--start" in run(command, "--help", human=True)
    run("inspect", OEM[0], "--frame", "EME2000", code=2)
    run("inspect", OEM[0], "--start", "2025-01-01T00:00:02Z", "--start",
        "2025-01-01T00:00:03Z", code=2)


## @brief Clipping must preserve the source interpolant, exact epochs and missing coverage.
def windows():
    result = run("closest", *CSV)
    assert result["tca_estimate_ns"] == "5000000000" and result["miss_m"] == 30
    assert math.isclose(result["relative_speed_mps"], 100)
    text = run("closest", *CSV, human=True)
    assert "30 m" in text and "5.000000000 s" in text
    utc = run("closest", *OEM, "--start", "2025-01-01T00:00:06.000000001Z")
    assert utc["tca_estimate_utc"] == "2025-01-01T00:00:06.000000001Z"
    assert utc["tca_estimate_ns"] == utc["begin_ns"] == "1735689643000000001"
    partial = ["--start", "-1.25", "--stop", "3"]
    clipped = run("closest", *CSV, *partial)
    assert not clipped["full_coverage"] and clipped["complete"]
    assert clipped["requested_start_ns"] == "-1250000000" and clipped["begin_ns"] == "0"
    assert clipped["tca_estimate_ns"] == clipped["end_ns"] == "3000000000"
    assert math.isclose(clipped["miss_m"], math.hypot(30, 200))
    strict = run("closest", *CSV, *partial, "--require-full-coverage", code=4)
    assert not strict["complete"] and strict["miss_m"] == clipped["miss_m"]
    for command in (["inspect", CSV[0]], ["closest", *CSV]):
        run(*command, "--require-full-coverage", code=2)
        run(*command, "--start", 10, code=4)
        run(*command, "--start", 9, "--stop", 8, code=2)
        run(*command, "--stop", "2025-01-01T00:00:05Z", code=2)
        run(*command, "--start", code=2)
    run("closest", *OEM, "--stop", "5", code=2)
    run("closest", CSV[0], OEM[1], code=2)
    run("closest", *CSV, "--max-gap-s", 0, code=2)


## @brief Resolve a UTC leap second against an absolute TAI companion without rounding.
# @param tmp Directory for synthetic absolute CSVs.
def leap(tmp):
    a, b = tmp / "utc.csv", tmp / "tai.csv"
    a.write_text("utc,x_m,y_m,z_m\n2016-12-31T23:59:59Z,0,0,0\n2017-01-01T00:00:00Z,0,0,0\n")
    b.write_text("tai_ns,x_m,y_m,z_m\n1483228835000000000,0,-1,0\n1483228837000000000,0,1,0\n")
    row = run("closest", a, b, "--start", "2016-12-31T23:59:60Z", "--require-full-coverage")
    assert row["tca_estimate_ns"] == "1483228836000000000" and row["miss_m"] == 0
    assert row["tca_estimate_utc"] == "2016-12-31T23:59:60.000000000Z"


## @brief Compare competing extrema inside one cubic Hermite segment, well outside 1 km.
# @param tmp Directory for analytic trajectories.
def extrema(tmp):
    a, b = tmp / "stationary.csv", tmp / "moving.csv"
    a.write_text("t_s,x_m,y_m,z_m\n0,0,0,0\n10,0,0,0\n")
    # x=(t-2)(t-5)(t-8), y=t-8, z=2000 attain the global minimum only at t=8.
    b.write_text("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
                 "0,-80,-8,2000,66,1,0\n10,80,2,2000,66,1,0\n")
    row = run("closest", a, b)
    assert row["tca_estimate_ns"] == "8000000000" and row["miss_m"] == 2000
    assert math.isclose(row["relative_speed_mps"], math.sqrt(325))
    # A fifth-order zero of the range derivative when x=(t-3)^3.
    b.write_text("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
                 "0,-27,0,0,27,0,0\n10,343,0,0,147,0,0\n")
    flat = run("closest", a, b)
    assert flat["tca_estimate_ns"] == "3000000000" and flat["miss_m"] < 1e-15
    b.write_text("t_s,x_m,y_m,z_m\n0,0,2,3\n5,0,0,3\n10,0,4,3\n")
    cusp = run("closest", a, b)
    assert cusp["tca_estimate_ns"] == "5000000000" and cusp["miss_m"] == 3
    b.write_text("t_s,x_m,y_m,z_m\n0,2,0,0\n10,2,0,0\n")
    plateau = run("closest", a, b)
    assert plateau["tca_estimate_ns"] == "0" and plateau["relative_speed_mps"] == 0
    # Keep velocity precision when the whole window spans a single nanosecond.
    tiny = run("closest", *CSV, "--start", "5.000000001", "--stop", "5.000000002")
    assert tiny["tca_estimate_ns"] == "5000000001"
    assert math.isclose(tiny["relative_speed_mps"], 100, abs_tol=1e-10)
    # A squared norm that underflows must not create a spurious plateau.
    b.write_text("t_s,x_m,y_m,z_m\n0,-1e-200,0,0\n10,1e-200,0,0\n")
    small = run("closest", a, b, code=4)
    assert small["miss_m"] is None and small["gaps"][0]["reason"] == "arithmetic_range"


## @brief An OEM segment break must not create an interpolated pass in the gap.
# @param tmp Directory for the two-segment OEM.
def segments(tmp):
    path = tmp / "gapped.oem"
    header, body = OEM[0].read_text().split("META_START")
    metadata = body.split("META_STOP")[0]
    path.write_text(header + "META_START" + metadata.replace("00:00:10", "00:00:04") +
                    "META_STOP\n2025-01-01T00:00:00 7000 0 0 0 7.5 0\n"
                    "2025-01-01T00:00:04 7000 30 0 0 7.5 0\n"
                    "META_START" + metadata.replace("00:00:00", "00:00:06") +
                    "META_STOP\n2025-01-01T00:00:06 7000 45 0 0 7.5 0\n"
                    "2025-01-01T00:00:10 7000 75 0 0 7.5 0\n")
    info = run("inspect", path, code=4)
    assert info["segments"] == 2 and info["min_step_s"] == info["max_step_s"] == 4
    assert info["gaps"] == [{"begin_ns": "1735689641000000000",
                             "end_ns": "1735689643000000000", "reason": "gap"}]
    best = run("closest", path, OEM[1], code=4)
    assert not best["full_coverage"] and math.isclose(best["miss_m"], math.hypot(30, 100))
    assert best["tca_estimate_utc"] == "2025-01-01T00:00:04.000000000Z"


## @brief Reject sparse spans even when clipping makes the inspected portion short.
def gaps():
    gap = run("inspect", CSV[0], "--max-gap-s", 5, code=4)
    assert not gap["complete"] and gap["gaps"][0]["reason"] == "spacing_limit"
    row = run("closest", *CSV, "--max-gap-s", 5, code=4)
    assert not row["complete"] and row["gaps"][0]["begin_ns"] == "4000000000"
    assert row["tca_estimate_ns"] == "4000000000"
    missing = run("closest", *CSV, "--max-gap-s", 5, "--start", 5, "--stop", 6, code=4)
    assert missing["tca_estimate_ns"] is None and missing["miss_m"] is None


if __name__ == "__main__":
    inspect()
    windows()
    with tempfile.TemporaryDirectory() as directory:
        leap(Path(directory))
        segments(Path(directory))
        extrema(Path(directory))
    gaps()
