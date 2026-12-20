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
# @return Parsed JSON, human text or the diagnostic for invalid inputs.
def invoke(*args, code=0, human=False):
    command = [sys.argv[1], "pc", *map(str, args)]
    result = subprocess.run(command if human else [*command, "--json"], text=True,
                            capture_output=True, check=False)
    assert result.returncode == code, (command, result.returncode, result.stderr, result.stdout)
    if code == 2:
        return result.stderr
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
    prediction = invoke(*CSV, *COV, "--methods", "disk,mc", "--trials", 8)
    assert prediction["complete"] and prediction["analysis"]["local"][0]["monte_carlo"]["trials"] == 8
    assert math.isclose(prediction["visits"][0]["estimates"][0]["pc"], reference(), rel_tol=1e-12)


## @brief Keep local plane trials and window crossing counts at their own scopes.
# @param tmp Temporary parent for the saved report.
def comparison(tmp):
    controls = ["--trials", 8192, "--seed", 17]
    saved = tmp / "pc"
    data = invoke(CASE, "--methods", "all", *controls, "--out", saved)
    assert data == json.loads((saved / "pc.json").read_text())
    analysis = data["analysis"]
    assert data["complete"] and "orbital" not in analysis
    assert "conjkit.orbital_sampling.sample" not in analysis["methods"]
    assert len(data["visits"][0]["estimates"]) == 4
    local = analysis["local"][0]["monte_carlo"]
    assert local["trials"] == 8192 and local["seed"] == "17"
    assert local["fraction"] == local["hits"] / 8192
    lo, hi = local["interval"]
    assert lo <= local["fraction"] <= hi and hi > 0
    rates = analysis["ephemeris"]
    assert "pc" not in rates and rates["evaluations"] > 0 and rates["unavailable"] == 0
    assert 0.001 < rates["expected_entries"] < 0.003
    repeat = invoke(CASE, "--method", "mc", *controls)
    assert repeat["analysis"]["local"][0]["monte_carlo"] == local
    # Constant position errors and straight motion imply at most one inward crossing.
    # The endpoints are 50 standard deviations from closest approach.
    missing = invoke(*CSV, *COV, "--methods", "disk,ephemeris", code=4)
    assert missing["screen_complete"] and not missing["complete"]
    assert math.isclose(missing["visits"][0]["estimates"][0]["pc"], reference(), rel_tol=1e-12)
    flux = missing["analysis"]["ephemeris"]
    assert flux["reason"] == "missing_velocity_covariance" and flux["expected_entries"] is None
    assert flux["gaps"][0]["objects"] == dict.fromkeys(("primary", "secondary"),
                                                       "missing_velocity_covariance")
    assert [o["covariance_dimensions"] for o in missing["objects"]] == [[3], [3]]
    window = invoke(*CSV, *COV, "--method", "ephemeris", "--ephemeris-model", "position-only")
    assert window["analysis"]["ephemeris"]["covariance_model"] == "position_only"
    assert math.isclose(window["analysis"]["ephemeris"]["expected_entries"],
                        reference(), rel_tol=2e-6)
    partial = invoke(*CSV, "--method", "ephemeris", code=4)["analysis"]["ephemeris"]
    assert partial["expected_entries"] is None and partial["unavailable"] > 0
    one = [*CSV, *COV[:2], "--method", "ephemeris"]
    partial = invoke(*one, code=4)["analysis"]["ephemeris"]
    assert all(gap["objects"] == {"primary": "missing_velocity_covariance",
                                   "secondary": "missing_covariance"} for gap in partial["gaps"])
    text = invoke(*one, code=4, human=True)
    assert "Primary" in text and "Secondary" in text and "cross-covariance" in text


## @brief Independent sphere flux for the 10 s pass with 30 m miss and 10 m position sigma.
# @param sigma Per-object velocity standard deviation in m/s, either 0 or 1.
# @return Expected count after integrating time and azimuth analytically.
def slow_entries(sigma):
    # u is the outward normal's Z component. The nominal Z coordinate runs from -5 to 5 m.
    # The time integral of the Z density at 5u is a normal CDF difference at 1 m/s.
    # Integrating the XY density over azimuth gives I0(30*r/100) at latitude radius r.
    n = 1024
    total = 0.
    for i in range(n + 1):
        u = 2*i/n - 1
        r2 = 25*(1-u*u)
        bessel = term = 1.
        for k in range(1, 18):
            term *= .0225*r2/(k*k)
            bessel += term
        time = .5*(math.erf((5*u+5)/math.sqrt(200)) - math.erf((5*u-5)/math.sqrt(200)))
        # The inward speed is the positive part of a normal with mean -u and variance 2 sigma².
        speed = max(0., -u) if sigma == 0 else (
            math.exp(-u*u/4)/math.sqrt(math.pi) - .5*u*math.erfc(.5*u))
        weight = 1 if i in (0, n) else 4 if i % 2 else 2
        total += weight*.25*math.exp(-(r2+900)/200)*bessel*time*speed
    return total*2/(3*n)


## @brief Distinguish absent velocity uncertainty from supplied zero and nonzero terms.
# @param tmp Directory for a slow encounter and independent covariance grids.
def velocity_covariance(tmp):
    other = tmp / "slow.csv"
    other.write_text("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
                     "0,7000030,0,-5,0,7500,1\n10,7000030,75000,5,0,7500,1\n")
    args = [CSV[0], other, *RADII, "--method", "ephemeris"]
    columns = [f"c{i}{j}" for i in range(1, 7) for j in range(1, i+1)]
    paths = [tmp/"first.csv", tmp/"second.csv"]
    full = ["--primary-covariance", paths[0], "--secondary-covariance", paths[1]]
    values = []
    for sigma in [0, 1]:
        for f, variance in zip(paths, [36, 64]):
            row = ",".join(str(variance if int(c[1]) <= 3 else sigma**2)
                           if c[1] == c[2] else "0" for c in columns)
            f.write_text("t_s," + ",".join(columns) + f"\n0,{row}\n10,{row}\n")
        output = invoke(*args, *full)
        assert all(obj["covariance_dimensions"] == [6] for obj in output["objects"])
        flux = output["analysis"]["ephemeris"]
        assert flux["covariance_model"] == "full_state" and flux["reason"] is None
        values.append(flux["expected_entries"])
        assert math.isclose(values[-1], slow_entries(sigma), rel_tol=1e-9)
    assert values[1] > 2.6 * values[0] > 0
    mixed = invoke(*args, *COV[:2], *full[2:], code=4)["analysis"]["ephemeris"]
    assert mixed["expected_entries"] is None
    assert mixed["gaps"][0]["objects"] == {"primary": "missing_velocity_covariance"}
    reduced = ["--ephemeris-model", "position-only"]
    for sources in [full, [*COV[:2], *full[2:]]]:
        report = invoke(*args, *sources, *reduced, code=4)["analysis"]["ephemeris"]
        assert report["reason"] == "unexpected_velocity_covariance" and report["expected_entries"] is None
    config = tmp / "position.yaml"
    config.write_text("pc: {ephemeris_model: position-only}\n")
    explicit = invoke(*args, *COV, "--config", config, "--explain")
    assert math.isclose(explicit["analysis"]["ephemeris"]["expected_entries"], values[0], rel_tol=1e-12)
    assert "conditional" in " ".join(explicit["analysis"]["assumptions"])
    invoke(*CSV, *COV, "--method", "disk", *reduced, code=2)
    invoke(*args, *COV, "--ephemeris-model", "zero", code=2)
    # A separate position series attached to an OEM must retain its dimension.
    files = []
    for name in ("A", "B"):
        f = tmp / (name + ".oem")
        f.write_text((EXAMPLES/f.name).read_text().split("COVARIANCE_START")[0])
        side = tmp / (name + "_absolute.csv")
        lines = (EXAMPLES/(name + "_cov.csv")).read_text().splitlines()
        side.write_text("\n".join("2025-01-01T00:00:" + line.split(",")[0].zfill(2) +
                                  line[line.index(","):] if line[0].isdigit()
                                  else line.replace("t_s,", "utc,") for line in lines))
        files.append(f)
    oem = invoke(*files, *RADII, "--primary-covariance", tmp/"A_absolute.csv",
                 "--secondary-covariance", tmp/"B_absolute.csv", "--method", "ephemeris", code=4)
    assert oem["analysis"]["ephemeris"]["reason"] == "missing_velocity_covariance"


## @brief A single shared covariance epoch cannot establish support throughout a window.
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
            "--secondary-covariance", tmp / "y_cov.csv", "--methods", "all", "--trials", 128]
    for singleton in (False, True):
        if singleton:
            for name in ["x", "y"]:
                (tmp / (name + "_cov.csv")).write_text("t_s," + ",".join(columns) + f"\n5,{lower}\n")
        report = invoke(*args, code=4)
        assert "orbital" not in report["analysis"]
        assert report["analysis"]["ephemeris"]["expected_entries"] is None
    # Clipping does not require a measured sample inside the clipped interval.
    assert invoke(CASE, "--methods", "all", "--start", "2025-01-01T00:00:01Z",
                  "--stop", "2025-01-01T00:00:09Z", "--trials", 8)["complete"]


## @brief An OEM covariance at the window start does not establish covariance at TCA.
# @param tmp Temporary directory for the reduced OEMs.
def singleton_oem(tmp):
    pair = [tmp / "A.oem", tmp / "B.oem"]
    for path in pair:
        original = (EXAMPLES / path.name).read_text()
        path.write_text(original.split("EPOCH = 2025-01-01T00:00:10")[0] + "COVARIANCE_STOP\n")
    local = invoke(*pair, *RADII, "--method", "disk", code=4)
    assert local["visits"][0]["estimates"][0]["reason"] == "missing_covariance"


## @brief Never substitute an orbit propagated from one epoch for the supplied paths.
# @param tmp Scratch directory where no report should be published.
def reject_propagation(tmp):
    saved = tmp / "retired"
    for name in ["orbital", "orbital_mc", "two_body", "conjkit.orbital_sampling.sample", "disk,orbital"]:
        selector = "--methods" if "," in name else "--method"
        error = invoke(CASE, selector, name, "--trials", 8, "--out", saved, code=2)
        assert "trajectory_mc" in error and "ensemble" in error, error
        assert not saved.exists()


## @brief A clipped interval retains the original synchronized knots needed for time search.
# @param tmp Temporary directory for two full Cartesian trajectories.
def orbital_covariance(tmp):
    files = [tmp / "orbital1.csv", tmp / "orbital2.csv"]
    columns = [f"c{i}{j}" for i in range(1, 7) for j in range(1, i+1)]
    args = [*files, *RADII, "--method", "ephemeris", "--ephemeris-model", "cara",
            "--start", "4.75", "--stop", "5.75"]
    for variance in (0, 1e-6):
        for i, path in enumerate(files):
            diagonal = [36 if not i else 64]*3 + [variance]*3
            row = ",".join(str(diagonal[int(c[1])-1]) if c[1] == c[2] else "0" for c in columns)
            lines = [f"{t},{7000000+30*i},{7500*t},{100*i*(t-5.25)},0,7500,{100*i},{row}"
                     for t in (0, 2, 4, 5, 6, 8, 10)]
            path.write_text("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps," + ",".join(columns)
                            + "\n" + "\n".join(lines) + "\n")
        answer = invoke(*args)["analysis"]["ephemeris"]
        assert answer["covariance_model"] == "cara_orbital" and answer["intervals"] == 2
        assert 0.00169 < answer["expected_entries"] < 0.00171
        audit = answer["covariance"]
        assert audit["policy"] == "cara" and audit["clipped_eigenvalues"] == 0
        assert (audit["search_lagrange"] > 0) == (variance == 0)
        assert (audit["search_transported"] > 0) == (variance > 0)
    strict = invoke(*args, "--covariance-policy", "strict")["analysis"]["ephemeris"]
    assert strict["covariance"]["policy"] == "strict"
    invoke(*args, "--covariance-policy", "other", code=2)
    # Removing outer support must fail rather than switching to a two-knot calculation.
    files[0].write_text("\n".join(files[0].read_text().splitlines()[:5]) + "\n")
    short = invoke(*args, code=4)["analysis"]["ephemeris"]
    assert short["expected_entries"] is None


## @brief Reject ambiguous requests and unused sampling controls before launching work.
def invalid():
    for flags in [["--methods", "mc,monte_carlo"], ["--methods", "auto,elrod"],
                  ["--method", "mc", "--trials", 0], ["--method", "disk", "--seed", 1],
                  ["--method", "mc", "--trials", 1000001],
                  ["--method", "auto", "--methods", "all"]]:
        invoke(CASE, *flags, code=2)


if __name__ == "__main__":
    automatic()
    sampling()
    with tempfile.TemporaryDirectory() as directory:
        reject_propagation(Path(directory))
        comparison(Path(directory))
        velocity_covariance(Path(directory))
        orbital_covariance(Path(directory))
        shared_epoch(Path(directory))
        singleton_oem(Path(directory))
    invalid()
