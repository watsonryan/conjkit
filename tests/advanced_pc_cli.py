## @file advanced_pc_cli.py
# @brief Exercise local method selection, finite-window counts and fixed-size sampling.
# @author Watson
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from screen_cli import reference

## @brief Public synthetic trajectory fixtures.
EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "screen"
## @brief Complete OEM pair with joint position and velocity errors.
CASE = EXAMPLES / "encounter.yaml"
## @brief Independent Gaussian errors for two spherical objects.
RADII = ["--primary-radius-m", 2, "--secondary-radius-m", 3, "--independent"]
## @brief Direct state files without covariance.
CSV = [EXAMPLES / "A.csv", EXAMPLES / "B.csv", *RADII]
## @brief Independent position-only errors on two straight-line paths.
COV = ["--primary-covariance", EXAMPLES / "A_cov.csv",
       "--secondary-covariance", EXAMPLES / "B_cov.csv"]


## @brief Check the exit status as well as the actual public text or JSON response.
# @param args Command-line arguments after pc.
# @param code Expected exit code.
# @param human Request the human-readable summary.
# @return Parsed JSON, human text or no value for invalid inputs.
def invoke(*args, code=0, human=False):
    command = [sys.argv[1], "pc", *map(str, args)]
    result = subprocess.run(command if human else [*command, "--json"], text=True,
                            capture_output=True, check=False)
    assert result.returncode == code, (command, result.returncode, result.stderr, result.stdout)
    if code == 2:
        return
    return result.stdout if human else json.loads(result.stdout)


## @brief Select a local estimate and preserve failures when the projection is ineligible.
def automatic():
    data = invoke(CASE, "--method", "auto", "--explain")
    local, = data["analysis"]["local"]
    assert data["complete"] and data["analysis"]["selection"] == "auto"
    assert local["selected"] == "conjkit.pc.disk"
    assert math.isclose(local["pc"], reference(), rel_tol=1e-12)
    assert len(local["diagnostics"]) == 4
    assert all(row["evaluations"] > 0 and row["refinement_delta"] >= 0
               for row in local["diagnostics"])
    output = invoke(CASE, "--method", "auto", "--explain", human=True).lower()
    assert "local" in output and "disk" in output and "covariance" in output
    for inputs, reason in [(CSV, "missing_covariance"),
                           ([*CSV, *COV, "--min-speed-mps", 101], "slow_encounter")]:
        row = invoke(*inputs, "--method", "auto", code=4)
        local, = row["analysis"]["local"]
        assert not row["complete"] and local["selected"] is None
        assert local["pc"] is None and local["reason"] == reason


## @brief Distinguish an empirical zero, a missing trial and a true quadrature result.
def sampling():
    args = [CASE, "--method", "mc", "--trials", 1, "--seed", 0]
    sample = invoke(*args)["analysis"]["local"][0]["monte_carlo"]
    assert sample["trials"] == 1 and sample["seed"] == "0" and sample["hits"] == 0
    assert sample["fraction"] == 0 and sample["confidence"] == .95
    assert sample["interval"][0] == 0 and math.isclose(sample["interval"][1], .975)
    unavailable = invoke(*CSV, "--method", "mc", code=4)
    missing = unavailable["analysis"]["local"][0]["monte_carlo"]
    assert missing["fraction"] is None and missing["reason"] == "missing_covariance"
    prediction = invoke(*CSV, *COV, "--methods", "disk,orbital", code=4)
    assert not prediction["complete"] and prediction["analysis"]["orbital"]["reason"]
    assert prediction["analysis"]["orbital"]["fraction"] is None
    assert math.isclose(prediction["visits"][0]["estimates"][0]["pc"], reference(), rel_tol=1e-12)


## @brief Keep repeated contact trials and expected crossing counts at their own scopes.
# @param tmp Temporary parent for the saved report.
def comparison(tmp):
    args = [CASE, "--methods", "all", "--trials", 8192, "--seed", 17]
    saved = tmp / "pc"
    data = invoke(*args, "--out", saved)
    assert data == json.loads((saved / "pc.json").read_text())
    analysis = data["analysis"]
    assert data["complete"] and len(analysis["methods"]) == 7
    assert len(data["visits"][0]["estimates"]) == 4
    local = analysis["local"][0]["monte_carlo"]
    for sample in (local, analysis["orbital"]):
        assert sample["trials"] == 8192 and sample["seed"] == "17"
        assert sample["fraction"] == sample["hits"] / 8192
        lo, hi = sample["interval"]
        assert lo <= sample["fraction"] <= hi and hi > 0
    assert analysis["orbital"]["epoch_ns"] == data["begin_ns"]
    rates = analysis["ephemeris"]
    assert "pc" not in rates and rates["evaluations"] > 0 and rates["unavailable"] == 0
    assert 0.001 < rates["expected_entries"] < 0.003
    repeat = invoke(CASE, "--methods", "orbital,mc", "--trials", 8192, "--seed", 17)
    assert repeat["analysis"]["orbital"] == analysis["orbital"]
    assert repeat["analysis"]["local"][0]["monte_carlo"] == local
    # Constant position errors and straight motion imply at most one inward crossing.
    # The endpoints are 50 standard deviations from closest approach.
    window = invoke(*CSV, *COV, "--method", "ephemeris")
    assert math.isclose(window["analysis"]["ephemeris"]["expected_entries"],
                        reference(), rel_tol=2e-6)
    partial = invoke(*CSV, "--method", "ephemeris", code=4)["analysis"]["ephemeris"]
    assert partial["expected_entries"] is None and partial["unavailable"] > 0


## @brief Accept simultaneous measured states with covariance support on opposite sides.
# @param tmp Temporary directory for the two state and covariance contacts.
def shared_epoch(tmp):
    columns = [f"c{i}{j}" for i in range(1, 7) for j in range(1, i+1)]
    lower = ",".join("1" if x[1] == x[2] else "0" for x in columns)
    for n, name in enumerate(["x", "y"]):
        times = (0, 5) if n == 0 else (5, 10)
        (tmp / (name + "_cov.csv")).write_text(
            "t_s," + ",".join(columns) + "\n" + "".join(f"{t},{lower}\n" for t in times))
        states = "".join(f"{t},7000000,{7500*t},{n*100*(t-5)},0,7500,{n*100}\n"
                         for t in (0, 5, 10))
        (tmp / (name + ".csv")).write_text("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n" + states)
    args = [tmp / "x.csv", tmp / "y.csv", *RADII, "--primary-covariance", tmp / "x_cov.csv",
            "--secondary-covariance", tmp / "y_cov.csv", "--method", "orbital", "--trials", 128]
    sample = invoke(*args)["analysis"]["orbital"]
    assert sample["epoch_ns"] == "5000000000"
    assert sample["begin_s"] == -5 and sample["end_s"] == 5 and sample["hits"] > 100
    # A single exact covariance measurement fixes the same joint distribution at t=5.
    for name in ["x", "y"]:
        (tmp / (name + "_cov.csv")).write_text("t_s," + ",".join(columns) + f"\n5,{lower}\n")
    assert invoke(*args)["analysis"]["orbital"] == sample
    boundary = invoke(*args, "--start", 5)["analysis"]["orbital"]
    assert boundary["epoch_ns"] == "5000000000" and boundary["begin_s"] == 0
    final = invoke(*args, "--stop", 5)["analysis"]["orbital"]
    assert final["epoch_ns"] == "5000000000" and final["end_s"] == 0
    outside = invoke(*args, "--start", "5.000000001", code=4)["analysis"]["orbital"]
    assert outside["fraction"] is None and outside["reason"] == "no_common_state_covariance_epoch"
    # Retain the full positive-definiteness check on an exact sample.
    (tmp / "x_cov.csv").write_text("t_s," + ",".join(columns) + f"\n5,-1,{lower[2:]}\n")
    invalid = invoke(*args, code=4)["analysis"]["orbital"]
    assert invalid["reason"] == "requires_positive_definite_full_covariance"
    assert invalid["fraction"] is None
    # A time clip inside the original state brackets does not create extra orbital anchors.
    clipped = invoke(CASE, "--method", "orbital", "--start", "2025-01-01T00:00:01Z",
                     "--stop", "2025-01-01T00:00:09Z", code=4)["analysis"]["orbital"]
    assert clipped["fraction"] is None and clipped["reason"] == "no_common_state_covariance_epoch"


## @brief A single simultaneous OEM covariance per track suffices only for the orbital model.
# @param tmp Temporary directory for the reduced OEMs.
def singleton_oem(tmp):
    pair = [tmp / "A.oem", tmp / "B.oem"]
    for path in pair:
        original = (EXAMPLES / path.name).read_text()
        path.write_text(original.split("EPOCH = 2025-01-01T00:00:10")[0] + "COVARIANCE_STOP\n")
    options = ["--method", "orbital", "--trials", 128]
    baseline = invoke(CASE, *options)["analysis"]["orbital"]
    assert invoke(*pair, *RADII, *options)["analysis"]["orbital"] == baseline
    local = invoke(*pair, *RADII, "--method", "disk", code=4)
    assert local["visits"][0]["estimates"][0]["reason"] == "missing_covariance"
    pair[0].write_text(pair[0].read_text().replace("COV_REF_FRAME = GCRF",
                                                  "COV_REF_FRAME = EME2000"))
    wrong = invoke(*pair, *RADII, *options, code=4)["analysis"]["orbital"]
    assert wrong["fraction"] is None and wrong["reason"] == "unsupported_frame"
    # An unrelated, unusable primary sample cannot mask the only common epoch.
    a = (EXAMPLES / "A.oem").read_text()
    b = (EXAMPLES / "B.oem").read_text()
    pair[0].write_text(a.replace("COV_REF_FRAME = GCRF", "COV_REF_FRAME = EME2000", 1))
    pair[1].write_text(b.split("EPOCH = ")[0] + "EPOCH = " + b.split("EPOCH = ")[-1])
    last = invoke(*pair, *RADII, *options)["analysis"]["orbital"]
    assert last["epoch_ns"] == "1735689647000000000" and last["end_s"] == 0


## @brief Reject ambiguous requests and unused sampling controls before launching work.
def invalid():
    for flags in [["--methods", "mc,monte_carlo"], ["--methods", "auto,elrod"],
                  ["--method", "mc", "--trials", 0], ["--method", "disk", "--seed", 1],
                  ["--method", "orbital", "--trials", 1000001],
                  ["--method", "auto", "--methods", "all"]]:
        invoke(CASE, *flags, code=2)


if __name__ == "__main__":
    automatic()
    sampling()
    with tempfile.TemporaryDirectory() as directory:
        comparison(Path(directory))
        shared_epoch(Path(directory))
        singleton_oem(Path(directory))
    invalid()
