## @file fleet_cli.py
# @brief Exercise all-pairs event detection and independent analytic minima.
# @author Watson
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

## @brief CLI under test.
CLI = Path(sys.argv[1]).resolve()
## @brief Synthetic rectilinear tracks on asynchronous state grids.
TRACKS = Path(__file__).resolve().parents[1] / "examples" / "screen"


## @brief Run a CLI operation, preserving its process status.
# @param args Command tokens.
# @param code Expected exit code.
# @return Captured process.
def run(*args, code=0):
    p = subprocess.run([CLI, *map(str, args)], text=True, capture_output=True)
    assert p.returncode == code, (args, p.returncode, p.stdout[:400], p.stderr[:600])
    return p


## @brief Verify TCA-only semantics, deterministic ordering and complete coverage accounting.
# @param tmp Temporary case directory.
def examples(tmp):
    src = tmp / "tracks"
    src.mkdir()
    for file in ["A.csv", "A_cov.csv", "B.csv", "B_cov.csv", "proposed.csv"]:
        shutil.copy(TRACKS / file, src / file)
    base = ["fleet", src, "--screen-radius-m", 100, "--independent", "--radius-m", 2.5, "--json"]
    saved = tmp / "saved"
    p = run(*base, "--out", saved, "--html", "--jobs", 2, "--progress")
    assert "100%" in p.stderr
    info = json.loads(p.stdout)
    assert info == json.loads((saved / "fleet.json").read_text())
    assert info["pairs"] == 3 and info["events"] == 1 and info["complete"]
    event, = [json.loads(s) for s in (saved / "results.jsonl").read_text().splitlines()]
    assert event["ids"] == ["A", "B"] and event["tca_ns"] == "5000000000"
    assert event["criteria"] == [True, True] and event["miss_m"] == 30
    assert math.isclose(event["pc"], .001699767294460626, rel_tol=1e-12)
    assert event["covariances"] == [[v, 0, v, 0, 0, v] for v in (36, 64)]
    assert event["covariance_dimensions"] == [3, 3]
    serial = tmp / "serial"
    run(*base, "--out", serial, "--tile-s", 2)
    assert (serial / "results.jsonl").read_bytes() == (saved / "results.jsonl").read_bytes()
    run("render", saved, "--out", tmp / "report")
    assert (tmp / "report/index.html").read_bytes() == (saved / "index.html").read_bytes()
    assert json.loads(run(*base, "--stop", 4.9).stdout)["events"] == 0
    assert json.loads(run(*base, "--start", 5).stdout)["events"] == 1
    assert not json.loads(run(*base, "--start", -1, "--require-full-coverage", code=4).stdout)["complete"]
    assert json.loads(run(*base, "--max-gap-s", 3, code=4).stdout)["unavailable_intervals"] > 0
    # At 10 km, A and proposed are at constant separation for the entire window.
    # There is no isolated TCA. Quiet mode must preserve the incomplete exit status.
    plateau = run("fleet", src, "--quiet", "--progress", "--json", code=4)
    assert not plateau.stderr and json.loads(plateau.stdout)["issues"][0]["reason"] == "plateau"
    assert not run(*base, "--quiet", "--progress").stderr
    run(*base, "--jobs", 0, code=2)
    run(*base, "--out", saved, code=6)
    (saved / "results.jsonl").write_text("{}\n")
    run("render", saved, "--out", tmp / "bad", code=3)
    mapping = tmp / "volumes.csv"
    mapping.write_text("id,u_km,v_km,w_km,radius_m\nA,.04,.1,.1,2\nB,.02,.1,.1,3\n")
    run("fleet", src, "--volumes", mapping, "--independent", "--out", tmp / "box")
    box = json.loads((tmp / "box/results.jsonl").read_text())
    assert box["criteria"] == [True, False]
    assert box["pc"] == event["pc"]
    mapping.write_text("id,u_km,v_km,w_km,radius_m\nA,.04,.1,.1,2\nB,,,,3\n")
    one = json.loads(run("fleet", src, "--volumes", mapping, "--independent", "--json").stdout)
    assert one["directional_events"] == one["pc_available"] == one["events"] == 1
    assert json.loads(run(*base, "--compute-pc", "never").stdout)["pc_available"] == 0

    # Supply position and velocity errors only for B. Its position block stays unchanged.
    full = [64, 0, 64, 0, 0, 64, .125, 0, 0, .25, 0, 0, 0, 0, .25, 0, 0, 0, 0, 0, .25]
    names = [f"c{i}{j}" for i in range(1, 7) for j in range(1, i + 1)]
    (src / "B_cov.csv").write_text("t_s," + ",".join(names) + "\n" +
        "".join(f"{t}," + ",".join(map(str, full)) + "\n" for t in (0, 10)))
    run(*base, "--out", tmp / "mixed")
    mixed = json.loads((tmp / "mixed/results.jsonl").read_text())
    assert mixed["covariance_dimensions"] == [3, 6]
    assert mixed["covariances"] == [event["covariances"][0], full]
    assert mixed["pc"] == event["pc"]

    # At 5 s both objects have only one nonzero projected variance. The
    # archived source matrices must be unchanged by the Foster floor.
    for obj in ("A", "B"):
        (src / f"{obj}_cov.csv").write_text(
            "t_s,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\n0,50,0,0,0,0,50\n10,50,0,0,0,0,50\n")
    clipped = tmp / "clipped"
    opts = [*base, "--pc-method", "foster", "--compute-pc", "required"]
    info = json.loads(run(*opts, "--out", clipped).stdout)
    assert info["covariance_policy"] == "cara" and info["pc_remediated"] == 1
    event = json.loads((clipped / "results.jsonl").read_text())
    assert event["covariances"] == [[50, 0, 0, 0, 0, 50]] * 2
    assert event["covariance"] == info["sample"][0]["covariance"]
    assert event["covariance"]["original_variances_m2"] == [100., 0.]
    assert event["covariance"]["adjusted_variances_m2"] == [100., 2.5e-7]
    assert event["covariance"]["remediated"] and event["pc"] is not None
    strict = json.loads(run(*opts, "--covariance-policy", "strict", code=4).stdout)
    assert strict["pc_available"] == strict["pc_remediated"] == 0
    assert strict["covariance_policy"] == "strict"
    run(*opts, "--covariance-policy", "unknown", code=2)


## @brief Screen each alternative against a different catalog's object and exclude self-pairs.
# @param tmp Temporary directory for synthetic OCM sources.
def identities(tmp):
    src = tmp / "identities"
    src.mkdir()
    tracks = TRACKS.parent / "tracss" / "tracks"
    a, b = (tracks / "001.ocm").read_text(), (tracks / "002.ocm").read_text()
    nominal = a.replace("DESIGNATOR = 001", "DESIGNATOR = 25544\nCATALOG_NAME = SATCAT\n"
                        "INTERNATIONAL_DESIGNATOR = 1998-067A")
    other = b.replace("DESIGNATOR = 002", "DESIGNATOR = 025544\nCATALOG_NAME = LOCAL\n"
                      "INTERNATIONAL_DESIGNATOR = 2025-001B")
    (src / "a.ocm").write_text(nominal)
    (src / "b.ocm").write_text(other)
    alternate = src / "alternative.ocm"
    args = ["fleet", src, "--screen-radius-m", 100, "--json"]
    padded = a.replace("DESIGNATOR = 001", "DESIGNATOR = 000025544\nCATALOG_NAME = SATCAT")
    alias = nominal.replace("25544", "X").replace("SATCAT", "OPS")
    for label, candidate in [("000025544", padded), ("X", alias)]:
        alternate.write_text(candidate)
        row = json.loads(run(*args).stdout)
        assert row["sources"] == 3 and row["objects"] == row["pairs"] == row["events"] == 2
        assert {(e["obj1"], e["obj2"], e["miss_m"]) for e in row["sample"]} == {
            ("25544", "025544", 30), (label, "025544", 30)}

    # TraCSS's external table has a single numeric key for both distinct objects.
    assert "25544" in run("fleet", src, "--tracss", code=2).stderr

    # Only the last file supplies the link between the local and international IDs.
    (src / "a.ocm").write_text(padded)
    bridge = src / "last.ocm"
    bridge.write_text(nominal)
    row = json.loads(run(*args).stdout)
    assert row["objects"] == 2 and row["pairs"] == row["events"] == 3
    volumes = tmp / "boxes.csv"
    volumes.write_text("id,u_km,v_km,w_km,radius_m\n000025544,.04,.1,.1,2\n025544,,,,3\n")
    row = json.loads(run("fleet", src, "--volumes", volumes, "--json").stdout)
    assert row["pairs"] == row["events"] == 1
    bridge.unlink()
    (src / "a.ocm").write_text(nominal)

    # A shared catalog key contradicts the international designators.
    alternate.write_text(nominal.replace("25544", "000025544").replace("1998-067A", "2025-002A"))
    run(*args, code=2)
    # Distinct spacecraft cannot share a report label.
    alternate.unlink()
    (src / "b.ocm").write_text(other.replace("025544", "25544"))
    run(*args, code=2)


## @brief Compare every pair with the closed-form line minimum, including many shared endpoints.
# @param tmp Temporary case directory.
def analytic(tmp):
    src = tmp / "many"
    src.mkdir()
    rng = random.Random(1327)
    tracks = {}
    for i in range(56):
        name = f"{i:03d}"
        v = [rng.randint(-200, 200) for _ in range(3)]
        x = [rng.randint(-700, 700) - 5 * u for u in v]
        tracks[name] = x, v
        times = [0, i % 4 + 1, 5, 6 + i % 4, 10]
        with (src / (name + ".csv")).open("w") as f:
            f.write("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n")
            for t in times:
                values = [t] + [a + b*t for a, b in zip(x, v)] + v
                f.write(",".join(map(str, values)) + "\n")
    expected = {}
    for a, (x, v) in tracks.items():
        for b, (y, w) in tracks.items():
            if a >= b:
                continue
            d = [k-j for k, j in zip(x, y)]
            dv = [k-j for k, j in zip(v, w)]
            t = -sum(u*z for u, z in zip(d, dv))/sum(z*z for z in dv)
            miss = math.sqrt(sum((u+t*z)**2 for u, z in zip(d, dv)))
            if 0 <= t <= 10 and miss <= 350:
                expected[a, b] = t, miss
    folder = tmp / "analytic"
    run("fleet", src, "--screen-radius-m", 350, "--jobs", 3, "--tile-s", 2, "--out", folder)
    events = [json.loads(s) for s in (folder / "results.jsonl").read_text().splitlines()]
    assert len(events) == len(expected) > 0
    for e in events:
        assert e["covariance_dimensions"] == e["covariances"] == [None, None]
        t, miss = expected.pop(tuple(e["ids"]))
        assert abs(int(e["tca_ns"]) - t * 1e9) <= 0.501
        assert abs(e["miss_m"] - miss) <= 2e-10
    assert not expected
    serial = tmp / "unpartitioned"
    run("fleet", src, "--screen-radius-m", 350, "--out", serial)
    assert (serial / "results.jsonl").read_bytes() == (folder / "results.jsonl").read_bytes()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as td:
        examples(Path(td))
        identities(Path(td))
        analytic(Path(td))
