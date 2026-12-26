## @file tracss_cli.py
# @brief Check reference matching and SI conversion with independently constructed minima.
# @author Watson
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from screen_cli import reference

## @brief Release or installed CLI under test.
CLI = Path(sys.argv[1]).resolve()


## @brief Exercise public commands and check process status.
# @param args Command tokens after the executable.
# @param code Expected exit status.
# @return Parsed JSON from standard output for valid reports.
def run(*args, code=0):
    result = subprocess.run([CLI, *map(str, args), "--json"], capture_output=True, text=True)
    assert result.returncode == code, (args, result.returncode, result.stderr, result.stdout[:400])
    return json.loads(result.stdout) if result.stdout else None


## @brief Construct a 30 m miss at 5 s, with each RTN covariance isotropic.
# @param tmp Working directory for this test.
# @return Fleet report directory and reference row in reverse object order.
def encounter(tmp):
    tracks = tmp / "tracks"
    tracks.mkdir()
    for name, offset, speed, variance in [("001", 0, 0, 36), ("002", 30, 100, 64)]:
        path = tracks / (name + ".csv")
        with path.open("w") as states, (tracks / (name + "_cov.csv")).open("w") as cov:
            states.write("utc,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n")
            cov.write("utc,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\n")
            for t in [0, 10]:
                utc = f"2025-01-01T12:00:{t:02}Z"
                states.write(f"{utc},{7000000+offset},{(t-5)*7500},{(t-5)*speed},0,7500,{speed}\n")
                cov.write(f"{utc},{variance},0,0,{variance},0,{variance}\n")
    results = tmp / "fleet"
    run("fleet", tracks, "--frame", "EME2000", "--independent", "--radius-m", "2.5",
        "--out", results)
    # Isotropic case with sigma = 10 m. Integrating the 5 m disk gives the
    # noncentral chi-square CDF at 0.25 with two degrees of freedom and λ=9.
    # Inject known timing, range and speed offsets independently of that Pc.
    row = dict(run_id=7, conj_id=101, obj1=2, obj2=1, met_criteria1=1, met_criteria2=1,
               epoch="2025-01-01 12:00:05.000000001", min_range="0.0300001", Vrel="0.10002",
               prob=reference(), obj1_file="folder, b/002.csv", obj2_file="001.csv")
    for i, x, speed, variance in [(1, 7000.03, .1, 64), (2, 7000, 0, 36)]:
        for field, value in zip(["x", "y", "z", "vx", "vy", "vz"], [x, 0, 0, 0, 7.5, speed]):
            row[field + str(i)] = value
        for field in ["11", "12", "13", "22", "23", "33"]:
            row[f"C{i}_{field}"] = variance if field[0] == field[1] else 0
    return results, row


## @brief Validate direction, timing, missing values and one-to-one association.
# @param tmp Scratch directory owned by the test.
def check(tmp):
    results, row = encounter(tmp)
    key = tmp / "key.csv.gz"

    ## @brief Replace the answer key with these synthetic rows.
    # @param records Rows in the desired output order.
    def write(*records):
        with gzip.open(key, "wt", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=records[0].keys())
            writer.writeheader()
            writer.writerows(records)

    args = ["benchmark", "tracss", "--results", results, "--reference", key]
    write(row)
    out = tmp / "report"
    score = run(*args, "--out", out, "--covariance-units", "m2")
    assert score == json.loads((out / "benchmark.json").read_text())
    raw = gzip.decompress(key.read_bytes())
    assert score["reference_csv_sha256"] == hashlib.sha256(raw).hexdigest()
    assert score["matched"] == score["pc_compared"] == 1 and score["complete"]
    assert score["metrics"]["pc_rel_error"]["max_abs"] < 1e-12
    assert score["missing"] == score["extra"] == score["pc_threshold_flips"] == 0
    with (out / "comparison.csv").open() as f:
        matched, = csv.DictReader(f)
    assert matched["status"] == "matched" and matched["conj_id"] == "101"
    assert float(matched["combined_radius_m"]) == 5
    assert matched["actual_file_1"] == "002.csv" and matched["reference_file_1"] == "folder, b/002.csv"
    assert math.isclose(float(matched["dt_ms"]), -1e-6, abs_tol=1e-14)
    assert math.isclose(float(matched["miss_error_m"]), -.0001, abs_tol=1e-9)
    assert math.isclose(float(matched["speed_error_mps"]), -.02, abs_tol=1e-9)
    for n in (1, 2):
        assert abs(float(matched[f"position_error_{n}_m"])) < 1e-8
        assert abs(float(matched[f"velocity_error_{n}_mps"])) < 1e-8
        assert abs(float(matched[f"covariance_error_{n}_m2"])) < 1e-10
    plain = tmp / "key.csv"
    plain.write_bytes(raw.splitlines(keepends=True)[0])
    run(*args[:-1], plain, code=2)
    plain.write_bytes(raw)
    assert run(*args[:-1], plain, "--covariance-units", "m2") == score
    assert run(*args, "--match-window-s", "0", code=5)["matched"] == 0
    defaults = tmp / "comparison.yaml"
    defaults.write_text("defaults: {match_window_s: 0, covariance_units: m2}\n")
    assert run(*args, "--config", defaults, code=5)["matched"] == 0
    restored = run(*args, "--config", defaults, "--match-window-s", "1")
    assert restored["matched"] == 1 and restored["covariance_units"] == "m2"
    narrow = run(*args, "--match-window-s", "1e-9")
    assert narrow["matched"] == 1 and narrow["metrics"]["covariance_error_1_m2"]["count"] == 0
    write({k: v * 1e-6 if k.startswith("C") else v for k, v in row.items()})
    converted = run(*args, "--covariance-units", "km2")["metrics"]
    assert converted["covariance_error_2_m2"]["max_abs"] < 1e-10
    write({k: v for k, v in dict(row, prob="NULL").items()
           if k in ("conj_id", "epoch", "obj1", "obj2", "Vrel", "min_range", "prob")})
    sparse = run(*args)
    assert sparse["pc_missing_reference"] == 1 and sparse["pc_compared"] == 0
    assert sparse["sample"][0]["reference_pc"] is None and sparse["sample"][0]["actual_pc"] > 0
    assert sparse["metrics"]["position_error_1_m"]["max_abs"] is None
    assert sparse["complete"] and sparse["metrics"]["pc_abs_error"]["count"] == 0
    # Object 2's in-track direction is (0, 75, 1) / sqrt(5626).
    # Rotate unequal V and W variances independently of the implementation.
    rotated = tmp / "rotated"
    cov = tmp / "tracks" / "002_cov.csv"
    block = f"64,0,0,{(36*5625+25)/5626},{11*75/5626},{(36+25*5625)/5626}"
    cov.write_text(cov.read_text().replace("64,0,0,64,0,64", block))
    run("fleet", cov.parent, "--frame", "EME2000", "--out", rotated)
    write(dict(row, C1_22=36, C1_33=25))
    absent = run("benchmark", "tracss", "--results", rotated, "--reference", key,
                 "--covariance-units", "m2", code=4)
    assert absent["pc_missing_local"] == 1 and not absent["complete"]
    assert absent["sample"][0]["actual_pc"] is None and absent["sample"][0]["reference_pc"] > 0
    assert absent["metrics"]["covariance_error_1_m2"]["max_abs"] < 1e-10
    write(dict(row, obj2_file="unrelated.csv"))
    score = run(*args, code=5)
    assert score["missing"] == score["extra"] == 1 and score["matched"] == 0
    write(dict(row, met_criteria1=0))
    assert run(*args, code=5)["criteria_mismatches"] == 1
    write(dict(row, prob="0"))
    zero = run(*args, code=5)
    assert zero["pc_threshold_flips"] == 1
    assert zero["sample"][0]["reference_pc"] == 0
    assert all(t["above_only_local"] == 1 for t in zero["thresholds"])
    assert zero["metrics"]["pc_rel_error"]["count"] == 0
    assert zero["metrics"]["pc_abs_error"]["count"] == 1
    write(dict(row, prob="1e-4"))
    assert run(*args)["pc_threshold_flips"] == 0
    write(dict(row, conj_id=102, epoch="2025-01-01T12:00:04Z"), row)
    out = tmp / "repeat"
    score = run(*args, "--out", out, code=5)
    assert score["matched"] == score["missing"] == 1
    with (out / "comparison.csv").open() as f:
        assert {r["conj_id"]: r["status"] for r in csv.DictReader(f)} == {
            "101": "matched", "102": "missing"}
    write(row, row)
    run(*args, code=2)
    write(dict(row, prob="NaN"))
    run(*args, code=2)
    write(dict(row, y1=""))
    run(*args, code=2)
    write(row)
    # Older inventories used 21 values even for a position-only measurement.
    # Keep the digest valid so the reader has to check each matrix's shape.
    records = results / "results.jsonl"
    event = json.loads(records.read_text())
    event.pop("covariance_dimensions", None)
    event["covariances"] = [values[:6] + [0] * 15 for values in event["covariances"]]
    event["covariances"][1][-1] = 1e-4
    inventory = results / "checksums.json"
    checksums = json.loads(inventory.read_text())
    for dims in (None, [3, 6], [6, 6]):
        if dims:
            event["covariance_dimensions"] = dims
        records.write_text(json.dumps(event) + "\n")
        checksums[records.name] = hashlib.sha256(records.read_bytes()).hexdigest()
        inventory.write_text(json.dumps(checksums))
        if dims == [3, 6]:
            run(*args, code=3)
        else:
            metrics = run(*args, "--covariance-units", "m2")["metrics"]
            for n in (1, 2):
                assert metrics[f"covariance_error_{n}_m2"]["max_abs"] < 1e-10
    key.write_bytes(key.read_bytes()[:-3])
    run(*args, code=3)


## @brief A second trajectory can disambiguate a basename even when it has no events.
# @param tmp Test workspace.
def alternatives(tmp):
    src = tmp / "alternatives"
    example = Path(__file__).resolve().parents[1] / "examples" / "tracss" / "tracks"
    for folder in ("near", "far"):
        (src / folder).mkdir(parents=True)
    primary = (example / "001.ocm").read_text()
    (src / "near/001.ocm").write_text(primary)
    # The second trajectory is 20 km away, outside the 10 km screening sphere.
    (src / "far/001.ocm").write_text(primary.replace("7000 ", "7020 ").replace(
        "OBJECT_DESIGNATOR = 001", "OBJECT_DESIGNATOR = 1"))
    (src / "002.ocm").write_bytes((example / "002.ocm").read_bytes())
    results = tmp / "two-paths"
    fleet = run("fleet", src, "--tracss", "--out", results)
    assert fleet["pairs"] == 2 and fleet["events"] == 1
    key = tmp / "path-key.csv"
    columns = "conj_id,obj1,obj2,epoch,Vrel,min_range"
    row = "A,2,001,2025-01-01T12:00:05.000000001Z,.1,.03"
    args = ["benchmark", "tracss", "--results", results, "--reference", key]

    ## @brief Point the key at one primary, moving the unique secondary's prefix.
    # @param path Relative primary path, or basename to test ambiguity.
    def select(path):
        key.write_text(columns + ",obj1_file,obj2_file\n" + row + ",copy/002.ocm," + path + "\n")

    select("far/001.ocm")
    score = run(*args, code=5)
    assert score["matched"] == 0 and score["missing"] == score["extra"] == 1
    select("001.ocm")
    run(*args, code=2)
    key.write_text(columns + "\n" + row + "\n")
    run(*args, code=2)
    select("near/001.ocm")
    assert run(*args)["matched"] == 1

    # An older report with an unrepresented alternative cannot prove the match.
    fleet.pop("alternative_files", None)
    report, inventory = results / "fleet.json", results / "checksums.json"
    report.write_text(json.dumps(fleet))
    checksums = json.loads(inventory.read_text())
    checksums["fleet.json"] = hashlib.sha256(report.read_bytes()).hexdigest()
    inventory.write_text(json.dumps(checksums))
    run(*args, code=3)


## @brief Require two matches when a greedy nearest-neighbor rule would miss one.
# @param tmp Test workspace.
def competing(tmp):
    src = tmp / "repeat-tracks"
    src.mkdir()
    for i in (0, 1):
        with (src / f"{i}.csv").open("w") as f:
            f.write("utc,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n")
            for t in (0, 10, 20):
                z = i * 100 * (t - 5) * (t - 15)
                f.write(f"2025-01-01T00:00:{t:02}Z,{7000000+i*30},{t*7500},{z},"
                        f"0,7500,{i*200*(t-10)}\n")
    results = tmp / "repeated"
    run("fleet", src, "--frame", "EME2000", "--out", results)
    file = tmp / "multiple.csv"
    file.write_text("conj_id,obj1,obj2,epoch,Vrel,min_range\n"
                    "A,0,1,2025-01-01T00:00:08Z,1,.03\n"
                    "B,0,1,2025-01-01T00:00:01Z,1,.03\n")
    score = run("benchmark", "tracss", "--results", results, "--reference", file,
                "--match-window-s", "8")
    assert score["matched"] == 2
    assert [r["dt_ms"] for r in score["sample"]] == [7000, 4000]


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmpdir:
        check(Path(tmpdir))
        alternatives(Path(tmpdir))
        competing(Path(tmpdir))
