## @file ocm_cli.py
# @brief Verify OCM epochs, encounter geometry and covariance rotation with synthetic states.
# @author Watson

import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from screen_cli import reference

## @brief Independent synthetic EME2000 pair and analytic key.
EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "tracss"
## @brief Shift the pair to midnight to exercise offset and calendar rollover.
PRIMARY = (EXAMPLE / "tracks/001.ocm").read_text().replace("T12:00:", "T00:00:")
## @brief Secondary with 100 m/s relative velocity.
SECONDARY = (EXAMPLE / "tracks/002.ocm").read_text().replace("T12:00:", "T00:00:")
## @brief Independent errors and 5 m combined hard-body radius.
OPTIONS = ["--screen-radius-m", 100, "--primary-radius-m", 2, "--secondary-radius-m", 3,
           "--independent"]


## @brief Exercise the installed trajectory commands with OCM inputs.
# @param args Command, input files and options.
# @param code Expected process exit status.
# @return Parsed report or diagnostic for rejected inputs.
def run(*args, code=0):
    result = subprocess.run([sys.argv[1], *map(str, args), "--json"], text=True,
                            capture_output=True)
    assert result.returncode == code, (args, result.stderr, result.stdout)
    return result.stderr if code == 2 else json.loads(result.stdout)


## @brief Add uncorrelated velocity errors to every position knot.
# @param source KVN fixture with position covariance only.
# @param variance Per-axis velocity variance in km²/s².
# @return KVN fixture with a six-state covariance at each knot.
def full(source, variance="1e-12"):
    source = source.replace("COV_TYPE = CARTP", "COV_TYPE = CARTPV").replace(
        "COV_UNITS = [km,km,km]", "COV_UNITS = [km,km,km,km/s,km/s,km/s]")
    extra = f" 0 0 0 {variance} 0 0 0 0 {variance} 0 0 0 0 0 {variance}"
    return "\n".join(line + extra if line.endswith("e-6") else line for line in source.splitlines())


## @brief Express the inertial XY covariance [[25, 8], [8, 49]] m² on three source grids.
# @param axes Inertial or frozen local frame.
# @return Synthetic primary trajectory with anisotropic, correlated position covariance.
def anisotropic(axes):
    source = PRIMARY.replace("RSW_INERTIAL", axes)
    for t in [0, 4, 10]:
        # The first axis rotates from +X toward +Y. TNW has T along +Y at all knots.
        angle = {"EME2000": 0, "TNW_INERTIAL": math.pi / 2,
                 "RSW_INERTIAL": math.atan2(7.5 * t, 7000)}[axes]
        c, s = math.cos(2 * angle), math.sin(2 * angle)
        xx, xy, yy = 37 - 12*c + 8*s, 8*c + 12*s, 37 + 12*c - 8*s
        source = source.replace(f"\n{t} 36e-6 0 36e-6 0 0 36e-6",
                                f"\n{t} {xx}e-6 {xy}e-6 {yy}e-6 0 0 100e-6")
    return source


## @brief Isotropic errors stay constant across three knots even with deterministic velocity.
# @param directory Temporary source files for equivalent inertial, RSW and TNW cases.
def isotropic(directory):
    a, b = directory / "primary.ocm", directory / "secondary.ocm"
    args = ["pc", a, b, *OPTIONS, "--method", "ephemeris", "--ephemeris-model"]
    for model in ["full-state", "position-only"]:
        first, second = PRIMARY, SECONDARY
        if model == "full-state":
            first, second = full(first, "0"), full(second, "0")
        a.write_text(first.replace("RSW_INERTIAL", "EME2000"))
        b.write_text(second.replace("TNW_INERTIAL", "EME2000"))
        baseline = run(*args, model)["analysis"]["ephemeris"]
        assert math.isclose(baseline["expected_entries"], reference(), rel_tol=1e-12)
        a.write_text(first)
        b.write_text(second)
        assert run(*args, model)["analysis"]["ephemeris"] == baseline

    # Even a one-ULP physical change in position variance contradicts fixed velocity errors.
    a.write_text(full(PRIMARY, "0").replace("4 36e-6", "4 36.00000000000001e-6"))
    b.write_text(full(SECONDARY, "0"))
    gap = run(*args, "full-state", code=4)["analysis"]["ephemeris"]
    assert gap["expected_entries"] is None and gap["reason"] == "invalid_interpolant"
    a.write_text(PRIMARY.replace("7000 0 0 0 7.5 0", "7000 0 0 7.5 0 0"))
    assert "undefined OCM orbital frame" in run("inspect", a, code=2)


## @brief Round-trip all 21 entries through two independently specified local bases at TCA.
# @param directory Scratch space for one synthetic pair and a fleet report per frame.
def round_trip(directory):
    folder = directory / "inclined"
    folder.mkdir()
    # At +4 s, r is parallel to (2,2,1), v to (10,-2,11), and r × v to (2,-1,-2).
    # These integer rows are 15 times the exact inertial-to-local direction cosines.
    frames = {"RSW_INERTIAL": [(10, 10, 5), (5, -10, 10), (10, -5, -10)],
              "TNW_INERTIAL": [(10, -2, 11), (-5, -14, 2), (10, -5, -10)]}
    # Strict diagonal dominance gives a positive definite matrix with a nonsymmetric cross block.
    p = [[80 + i if i == j else 1 + min(i, j) + 2 * max(i, j) for j in range(6)] for i in range(6)]
    target = [225 * p[i][j] for i in range(6) for j in range(i + 1)]
    for name, rows in frames.items():
        lower = [sum(rows[i % 3][k] * rows[j % 3][l] * p[i // 3 * 3 + k][j // 3 * 3 + l]
                     for k in range(3) for l in range(3)) for i in range(6) for j in range(i + 1)]
        for n, src in enumerate([PRIMARY, SECONDARY]):
            prefix, rest = full(src).split("TRAJ_UNITS = ")
            units = rest.splitlines()[0]
            cov = rest.split("TRAJ_STOP")[1].split("\n0 ", 1)[0]
            cov = cov.replace("RSW_INERTIAL", name).replace("TNW_INERTIAL", name)
            lines = [prefix + "TRAJ_UNITS = " + units]
            for t in (0, 4, 10):
                dt = t - 4
                lines.append(f"{t} {4600+5*dt+.03*n} {4600-dt} {2300+(5.5+.1*n)*dt} 5 -1 {5.5+.1*n}")
            lines.append("TRAJ_STOP" + cov.rstrip())
            for t in (0, 4, 10):
                lines.append(str(t) + " " + " ".join(f"{x}e-6" for x in lower))
            (folder / f"{n}.ocm").write_text("\n".join(lines) + "\nCOV_STOP\n")
        output = directory / name
        summary = run("fleet", folder, "--screen-radius-m", 100, "--out", output)
        event = json.loads((output / "results.jsonl").read_text())
        assert summary["sample"][0]["tca"].endswith("00:00:04.000000001Z")
        assert event["covariances"][0] == target


## @brief Check valid inputs, analytic references and malformed histories.
# @param directory Scratch directory for the two synthetic orbit messages.
def check(directory):
    a, b = directory / "a.ocm", directory / "b.txt"
    a.write_text(PRIMARY)
    b.write_text(SECONDARY)
    info = run("inspect", a)
    assert info["covariance_dimensions"] == [3]
    assert info["format"] == "OCM" and info["id"] == "001"
    assert info["interpolation"] == ["cubic_hermite"]
    assert info["samples"] == info["covariances"] == 3 and info["covariance_intervals"] == 2
    assert info["od_epoch_utc"] == "2024-12-31T23:59:59.999999999Z"
    assert info["begin_utc"] == "2025-01-01T00:00:01.000000001Z"
    assert info["end_utc"] == "2025-01-01T00:00:09.000000001Z"
    closest = run("closest", a, b)
    assert int(closest["tca_estimate_ns"]) == int(info["usable_begin_ns"]) + 4_000_000_000
    assert closest["miss_m"] == 30 and closest["relative_speed_mps"] == 100
    visit = run("screen", a, b, *OPTIONS)["visits"][0]
    # Independent circular Gaussian disk probability for miss/sigma = 3 and radius/sigma = 0.5.
    assert math.isclose(visit["pc"], reference(), rel_tol=1e-12)
    missing = run("pc", a, b, *OPTIONS, "--method", "ephemeris", code=4)
    assert missing["analysis"]["ephemeris"]["reason"] == "missing_velocity_covariance"
    a.write_text(full(PRIMARY))
    assert run("inspect", a)["covariance_dimensions"] == [6]
    b.write_text(full(SECONDARY))
    report = run("pc", a, b, *OPTIONS, "--methods", "disk,mc", "--trials", 16)
    sample = report["analysis"]["local"][0]["monte_carlo"]
    assert sample["trials"] == 16 and sample["reason"] is None
    assert math.isclose(report["visits"][0]["estimates"][0]["pc"], reference(), rel_tol=1e-12)

    b.write_text(SECONDARY)
    for axes in ["EME2000", "RSW_INERTIAL", "TNW_INERTIAL"]:
        a.write_text(anisotropic(axes))
        visit = run("screen", a, b, *OPTIONS)["visits"][0]
        assert math.isclose(visit["plane"]["xx_m2"], 101 + math.sqrt(208), rel_tol=1e-13)
        assert math.isclose(visit["plane"]["yy_m2"], 101 - math.sqrt(208), rel_tol=1e-13)
        if axes == "EME2000":
            baseline = visit["pc"]
        else:
            assert math.isclose(visit["pc"], baseline, rel_tol=1e-12)

    leap = PRIMARY.replace("2025-001T00:00:00.000000001", "2016-12-31T23:59:59.000000001")
    a.write_text(leap.replace("2025-01-01T00:00:09.000000001", "9"))
    assert run("inspect", a)["begin_utc"] == "2016-12-31T23:59:60.000000001Z"

    pva = PRIMARY.replace("TRAJ_TYPE = CARTPV", "TRAJ_TYPE = CARTPVA").replace(
        "km/s]", "km/s, km/s**2, km/s**2, km/s**2]")
    a.write_text(pva.replace(" 7.5 0\n", " 7.5 0 -0.008 0 0\n"))
    assert run("inspect", a)["samples"] == 3

    for field, replacement, reason in [
        ("TIME_SYSTEM = UTC", "TIME_SYSTEM = TAI", "UTC"),
        ("TIME_SYSTEM = UTC", "TIME_SYSTEM = UTC\nTIME_SYSTEM = UTC", "duplicate"),
        ("CENTER_NAME = EARTH", "CENTER_NAME = MOON", "EARTH"),
        ("STOP_TIME = 10", "STOP_TIME = 9", "STOP_TIME"),
        ("TRAJ_ID = 1", "INTERPOLATION = LAGRANGE", "Hermite"),
        ("TRAJ_ID = 1", "INTERPOLATION_DEGREE = 5", "Hermite"),
        ("7000 75", "nan 75", "number"),
        ("7000 75", "1e999 75", "number"),
        ("7000 75", "1e-999 75", "number"),
        ("COV_UNITS = [km,km,km]", "COV_UNITS = [m,m,m]", "COV_UNITS"),
        ("TRAJ_REF_FRAME = EME2000", "TRAJ_REF_FRAME = ITRF", "EME2000"),
        ("km/s, km/s", "m/s, km/s", "TRAJ_UNITS"),
        ("+1", "-1", "usable"),
        ("4 7000", "0 7000", "increase"),
        ("4 36e-6", "5 36e-6", "epoch"),
        ("LTM", "FULL", "LTM"),
        ("RSW_INERTIAL", "RSW_ROTATING", "COV_REF_FRAME"),
        ("TRAJ_STOP", "", "TRAJ"),
        ("OD_STOP", "", "OD"),
    ]:
        a.write_text(PRIMARY.replace(field, replacement))
        assert reason in run("inspect", a, code=2), field


## @brief Prevent a switch of spacecraft from masquerading as a new 85 m encounter.
# @param root Scratch directory for nominal, replacement and secondary tracks.
def identity(root):
    a, b = root / "nominal.ocm", root / "proposed.ocm"
    folder = root / "against"
    folder.mkdir()
    third = PRIMARY.replace("DESIGNATOR = 001", "DESIGNATOR = 003").replace("7000 ", "7000.115 ")
    (folder / "third.ocm").write_text(third)
    compare = ["compare-trajectories", a, b, "--against", folder, "--screen-radius-m", 100]
    a.write_text(PRIMARY)
    b.write_text(SECONDARY)
    assert run("closest", b, folder / "third.ocm")["miss_m"] == 85
    out = root / "invalid"
    error = run(*compare, "--out", out, code=2)
    assert "001" in error and "002" in error and not out.exists()

    # The same geometry is legitimate when the provider identifies the same primary.
    b.write_text(SECONDARY.replace("DESIGNATOR = 002", "DESIGNATOR = 001"))
    assert run(*compare)["summary"]["introduced"] == 1
    # Without a shared numeric catalog, a leading zero can be significant.
    b.write_text(SECONDARY.replace("DESIGNATOR = 002", "DESIGNATOR = 1"))
    run(*compare, code=2)
    b.write_text(PRIMARY.replace("ORIGINATOR = Example", "ORIGINATOR = Other"))
    run(*compare, code=2)
    base = "OBJECT_DESIGNATOR = 001"
    meta = ("OBJECT_DESIGNATOR = 25544\nCATALOG_NAME = SATCAT\nOBJECT_NAME = SAME\n"
            "INTERNATIONAL_DESIGNATOR = 2025-001A")
    a.write_text(PRIMARY.replace(base, meta))
    info = run("inspect", a)
    assert info["id"] == "25544" and info["catalog"] == "SATCAT"
    assert info["international_designator"] == "2025-001A" and info["object_name"] == "SAME"
    padded = meta.replace("25544", "000025544").split("\nINTERNATIONAL")[0]
    b.write_text(SECONDARY.replace("OBJECT_DESIGNATOR = 002", padded))
    result = run(*compare)
    assert result["identity_match"] == "same" and result["identity_basis"] == "catalog_id"
    assert result["catalog"] == "SATCAT"
    assert (result["nominal_id"], result["proposed_id"]) == ("25544", "000025544")
    run("closest", a, b, code=2)
    aliases = root / "aliases"
    aliases.mkdir()
    (aliases / "alias.ocm").write_text(a.read_text())
    run("catalog", b, "--against", aliases, code=2)
    (aliases / "alias2.ocm").write_text(b.read_text())
    run("catalog", folder / "third.ocm", "--against", aliases, "--jobs", 2, code=2)
    config = root / "labels.yaml"
    config.write_text("objects:\n  - {id: A, ephemeris: nominal.ocm}\n"
                      "  - {id: B, ephemeris: proposed.ocm}\nscreening: {radius_m: 100}\n")
    run("screen", config, code=2)

    # Check both directions of contradiction even when one ID agrees.
    for wrong in (meta.replace("2025-001A", "2025-001B"), meta.replace("25544", "25545"),
                  meta.replace("2025-001A", "2025-001b"),
                  padded.replace("SATCAT", "LOCAL"), "OBJECT_DESIGNATOR = UNKNOWN"):
        b.write_text(SECONDARY.replace("OBJECT_DESIGNATOR = 002", wrong))
        run(*compare, code=2)

    # A common international designator connects an OCM and OEM. A name alone cannot.
    oem = (EXAMPLE.parent / "screen/A.oem").read_text().replace("GCRF", "EME2000")
    mixed = root / "alternative.oem"
    mixed.write_text(oem)
    assert run("compare-trajectories", a, mixed, "--against", folder)["identity_basis"] == (
        "international_designator")
    run("screen", a, mixed, "--screen-radius-m", 100, code=2)
    mixed.write_text(oem.replace("2025-001A", "25544").replace("SAT-A", "SAME"))
    run("compare-trajectories", a, mixed, "--against", folder, code=2)
    for identifier in ("UNKNOWN", "unknown"):
        a.write_text(PRIMARY.replace(base, "OBJECT_DESIGNATOR = " + identifier))
        b.write_text(a.read_text())
        run(*compare, code=2)


## @brief Reject repeated or reversed epochs across histories, even in unused padding.
# @param root Scratch directory for a two-object catalog.
def segments(root):
    folder = root / "segments"
    folder.mkdir()
    a, b = folder / "a.ocm", folder / "b.ocm"
    a.write_text(PRIMARY)
    header = SECONDARY.split("\n0 7000.03")[0] + "\n"
    left = header.replace("2025-01-01T00:00:09.000000001", "4")
    right = "TRAJ_START" + header.split("TRAJ_START")[1].replace("TRAJ_ID = 1", "TRAJ_ID = 2")
    start = "0 7000.03 0 -.4 0 7.5 .1\n"
    knot = "4 7000.03 30 0 0 7.5 .1\n"
    end = "10 7000.03 75 .6 0 7.5 .1\nTRAJ_STOP\n"
    # The left arc reaches a 30 m minimum at +4 s. The new estimate jumps 1 km in Z.
    b.write_text(left + start + knot + end + right.replace("+1", "4") +
                 "0 7000.03 0 .6 0 7.5 .1\n4 7000.03 30 1 0 7.5 .1\n"
                 "10 7000.03 75 1.6 0 7.5 .1\nTRAJ_STOP\n")
    fleet_args = ("fleet", folder, "--screen-radius-m", 100)
    for args in [fleet_args, (*fleet_args, "--stop", "2025-01-01T00:00:04.000000001Z"),
                 (*fleet_args, "--stop", "2025-01-01T00:00:04.000000002Z"),
                 ("closest", a, b), ("screen", a, b, *OPTIONS), ("inspect", b)]:
        assert "increase strictly" in run(*args, code=2)

    # A single sample at the same knot on a continuous path gives exactly one minimum.
    b.write_text(header + start + knot + end)
    event, = run(*fleet_args)["sample"]
    assert event["miss_m"] == 30 and event["tca"] == "2025-01-01T00:00:04.000000001Z"

    # Equal states at the same epoch also fail, even with a different time representation.
    ordered = left + start + knot + "TRAJ_STOP\n"
    b.write_text(ordered + right.replace("+1", "4") +
                 "2025-01-01T00:00:04.000000001 7000.03 30 0 0 7.5 .1\n" + end)
    assert "increase strictly" in run("inspect", b, code=2)

    # A redundant +10 s state in the first segment still makes the file out of order.
    later = (right.replace("+1", "4.000000001") +
             "4.000000001 7000.03 30.0000000075 1e-10 0 7.5 .1\n" + end)
    b.write_text(left + start + knot + end + later)
    assert "increase strictly" in run("inspect", b, code=2)

    # One nanosecond later is a valid new epoch. The unsupported interval stays visible.
    b.write_text(ordered + later)
    joined = run("inspect", b, code=4)
    assert joined["segments"] == 2 and joined["available_intervals"] == 2
    assert joined["od_epoch_ns"] is None and joined["covariances"] == 0
    gap, = joined["gaps"]
    assert not joined["full_coverage"] and int(gap["end_ns"]) - int(gap["begin_ns"]) == 1


## @brief Compare the bundled pair, then add same-object alternatives and an expired product.
# @param root Empty workspace.
def fleet(root):
    report = root / "run"
    tracks = EXAMPLE / "tracks"
    args = ["--tracss", "--independent", "--combined-radius-m", 5, "--compute-pc", "required"]
    summary = run("fleet", tracks, *args, "--out", report)
    assert summary["clipped"] == 2 and summary["events"] == 1
    assert summary["directional_events"] == 2 and summary["pc_available"] == 1
    score = run("benchmark", "tracss", "--results", report, "--covariance-units", "m2",
                "--reference", EXAMPLE / "synthetic.csv", "--match-window-s", 0)
    assert score["matched"] == score["pc_compared"] == 1
    assert score["clipped"] == 2 and score["outside_window"] == score["no_overlap_pairs"] == 0
    assert score["start"] == summary["start"] and score["stop"] == summary["stop"]
    assert score["metrics"]["pc_rel_error"]["max_abs"] < 1e-12
    assert score["metrics"]["miss_error_m"]["max_abs"] == 0
    assert score["metrics"]["dt_ms"]["max_abs"] == 0
    # A saved record names why its estimate is absent. Any other text is a damaged report.
    damaged = root / "damaged"
    shutil.copytree(report, damaged)
    rows = (damaged / "results.jsonl").read_text()
    assert rows.count('"pc_reason":""') == 1
    (damaged / "results.jsonl").write_text(rows.replace('"pc_reason":""', '"pc_reason":"lost"'))
    rejected = subprocess.run([sys.argv[1], "benchmark", "tracss", "--results", damaged,
                               "--covariance-units", "m2", "--reference",
                               EXAMPLE / "synthetic.csv"], text=True, capture_output=True)
    assert rejected.returncode == 3 and "pc_reason" in rejected.stderr, rejected
    defaults = root / "fleet-defaults.yaml"
    defaults.write_text("defaults: {tracss: true, combined_radius_m: 5, tile_s: 2}\n")
    configured = run("fleet", tracks, "--config", defaults, "--independent")
    assert configured["tracss"] and configured["clipped"] == 2
    assert configured["pc_available"] == 1 and configured["tile_ns"] == "2000000000"

    subset = root / "subset"
    candidates = subset / "candidates"
    candidates.mkdir(parents=True)
    a = (tracks / "001.ocm").read_text()
    (subset / "A.ocm").write_text(a)
    (subset / "B.txt").write_bytes((tracks / "002.ocm").read_bytes())
    (candidates / "alternate.ocm").write_text(a.replace("DESIGNATOR = 001", "DESIGNATOR = 1"))
    old = candidates / "expired.ocm"
    old.write_text(a.replace("DESIGNATOR = 001", "DESIGNATOR = 3").replace(
        "-0.000000002", "2024-12-18T12:00:00Z"))
    summary = run("fleet", subset, *args)
    assert summary["sources"] == 3 and summary["excluded_od_age"] == 1
    assert summary["objects"] == summary["pairs"] == summary["events"] == 2
    # Decimal aliases share a row. The expired file is outside the required roster.
    volumes = root / "tracss.csv"
    volumes.write_text("id,u_km,v_km,w_km,radius_m\n1,.1,.1,.1,2\n2,,,,3\n")
    summary = run("fleet", subset, "--tracss", "--volumes", volumes)
    assert summary["complete"] and summary["events"] == 2 and summary["excluded_od_age"] == 1
    volumes.write_text("id,u_km,v_km,w_km,radius_m\n1,.1,.1,.1,2\n")
    assert "002" in run("fleet", subset, "--tracss", "--volumes", volumes, code=2)
    old.write_text(a.split("OD_START")[0])
    assert "OD_EPOCH" in run("fleet", subset, *args, code=2)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
        isotropic(Path(tmp))
        round_trip(Path(tmp))
        identity(Path(tmp))
        segments(Path(tmp))
        fleet(Path(tmp))
