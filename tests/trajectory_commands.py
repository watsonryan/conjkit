## @file trajectory_commands.py
# @brief Check catalog coverage, changes of trajectory and local probability comparisons.
# @author Watson
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from screen_cli import reference

## @brief Bundled trajectories, covariance samples and pair settings.
EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "screen"


## @brief Run the same executable that a user installs, including its process exit status.
# @param args Command and argument tokens before the JSON switch.
# @param code Expected exit status.
# @return Parsed result or diagnostic.
def invoke(*args, code=0):
    result = subprocess.run([sys.argv[1], *map(str, args), "--json"], text=True,
                            capture_output=True, check=False)
    assert result.returncode == code, (args, result.returncode, result.stderr, result.stdout)
    return json.loads(result.stdout or result.stderr)


## @brief A 2 km offset removes the B visit and introduces a C visit at the same epoch.
# @param tmp Temporary directory for the catalog, alternate trajectory and reports.
def catalog(tmp):
    directory = tmp / "tracks"
    directory.mkdir()
    primary = EXAMPLES / "A.csv"
    for member in ("C.csv", "B.csv"):
        (directory / member).write_bytes((EXAMPLES / "catalog" / member).read_bytes())
    (directory / "extra.sp3").write_text("unsupported input")
    proposed = tmp / "alternative.csv"
    proposed.write_bytes((EXAMPLES / "proposed.csv").read_bytes())
    against = ["--against", directory]
    row = invoke("catalog", primary, *against)
    b, c = row["results"]
    assert row["complete"] and row["screen_radius_m"] == 1000
    assert row["ignored"] == ["extra.sp3"]
    assert b["file"] == "B.csv" and b["nominal"]["visits"][0]["miss_m"] == 30
    assert c["file"] == "C.csv" and c["nominal"]["decision"] == "no_conjunction"
    compare = ["compare-trajectories", primary, proposed, *against]
    for flag in ("--delta-v-mps", "--burn-time", "--lead-s"):
        invoke(*compare, flag, "1", code=2)
    output = tmp / "comparison"
    cov = EXAMPLES / "A_cov.csv"
    data = invoke(*compare, "--primary-radius-m", 2, "--secondary-radius-m", 3,
                  "--primary-covariance", cov, "--proposed-covariance", cov,
                  "--independent", "--compute-pc", "required", "--out", output)
    assert data["complete"] and data == json.loads((output / "comparison.json").read_text())
    assert data["identity_match"] == "indeterminate" and data["identity_basis"] == "caller_assumed"
    assert data["nominal_id"] is None and data["proposed_id"] is None
    assert [r["change"] for r in data["results"]] == ["removed", "introduced"]
    assert data["results"][1]["proposed"]["visits"][0]["miss_m"] == 30
    assert math.isclose(data["results"][1]["proposed"]["visits"][0]["pc"], reference(),
                        rel_tol=1e-12)
    with (output / "summary.csv").open() as f:
        rows = list(csv.DictReader(f))
        assert [r["change"] for r in rows] == ["removed", "introduced"]
        assert all(r["identity_basis"] == "caller_assumed" for r in rows)

    # A shorter proposal starts after the nominal pass. Compare only after t=7.
    proposed.write_text("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
                        "7,7002000,52500,0,0,7500,0\n10,7002000,75000,0,0,7500,0\n")
    clipped = invoke(*compare, "--screen-radius-m", 100)
    assert all(r["change"] == "outside_both" and r["nominal"]["begin_ns"] == "7000000000"
               and r["proposed"]["begin_ns"] == "7000000000" for r in clipped["results"])
    # That intersection excludes both 5 s passes. A requested 0–10 s screen cannot rule them out.
    strict = invoke(*compare, "--screen-radius-m", 100, "--start", 0, "--stop", 10,
                    "--require-full-coverage", code=4)
    for row in strict["results"]:
        assert row["change"] == "indeterminate" and not row["complete"]
        for role in ("nominal", "proposed"):
            assert row[role]["decision"] == "indeterminate" and not row[role]["screen_complete"]

    # Do not lose valid results, or claim a removal, if a member has no coverage.
    (directory / "late.csv").write_text("t_s,x_m,y_m,z_m\n20,1,0,0\n30,2,0,0\n")
    partial = invoke(*compare, "--out", tmp / "partial", code=4)
    assert not partial["complete"] and len(partial["results"]) == 3
    assert partial["results"][2]["change"] == "indeterminate"
    assert partial["results"][2]["error"]
    with (tmp / "partial" / "summary.csv").open() as f:
        b, c, late = csv.DictReader(f)
        assert b["begin_ns"] == c["begin_ns"] == "7000000000"
        assert b["time_basis"] == "elapsed" and b["end_ns"] == "10000000000"
        assert late["error"] and not late["begin_ns"] and None not in late


## @brief Resolve each member's own uncertainty and radius and reject ambiguous sources.
# @param tmp Temporary directory for catalog members and physical inputs.
def members(tmp):
    directory = tmp / "catalog"
    directory.mkdir()
    args = ["catalog", EXAMPLES / "A.csv", "--against", directory]
    invoke(*args, code=2)
    (directory / "B.csv").write_bytes((EXAMPLES / "B.csv").read_bytes())
    (directory / "B_cov.csv").write_bytes((EXAMPLES / "B_cov.csv").read_bytes())
    radii = tmp / "radii.yaml"
    radii.write_text("objects: [{id: B, radius_m: 3}]\n")
    row = invoke(*args, "--screen-radius-m", 100, "--primary-radius-m", 2,
                 "--primary-covariance", EXAMPLES / "A_cov.csv", "--radii", radii,
                 "--compute-pc", "required", "--independent", "--pc-method", "elrod")
    member, = row["results"]
    visit, = member["nominal"]["visits"]
    assert math.isclose(visit["pc"], reference(), rel_tol=1e-12)
    assert visit["surface_clearance_m"] == 25
    radii.write_text("objects: [{id: C, radius_m: 3}]\n")
    invoke(*args, "--radii", radii, code=2)
    (directory / "C_cov.csv").write_bytes((EXAMPLES / "B_cov.csv").read_bytes())
    invoke(*args, code=2)

    # Provider IDs take precedence over file names. A repeated ID is not a second object.
    oems = tmp / "oems"
    oems.mkdir()
    a, b = EXAMPLES / "A.oem", EXAMPLES / "B.oem"
    (oems / "one.OEM").write_bytes(b.read_bytes())
    pair = ["--against", oems, "--screen-radius-m", 100]
    assert invoke("catalog", a, *pair)["results"][0]["nominal"]["objects"][1]["id"] == "2025-001B"
    different = tmp / "wrong.oem"
    different.write_text(a.read_text().replace("2025-001A", "2025-001D"))
    invoke("compare-trajectories", a, different, *pair, code=2)
    (oems / "two.oem").write_bytes(b.read_bytes())
    invoke("catalog", a, *pair, code=2)


## @brief An OEM declaration must not change the default CSV axes of another input.
# @param tmp Temporary directory for mixed-frame OEM and CSV inputs.
def frames(tmp):
    directory = tmp / "eme"
    directory.mkdir()
    nominal, proposal = tmp / "a.oem", tmp / "a-new.csv"
    for source, path in [("A.oem", nominal), ("B.oem", directory / "b.oem")]:
        path.write_text((EXAMPLES / source).read_text().replace("GCRF", "EME2000"))
    proposal.write_text("utc,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
                        "2025-01-01T00:00:00Z,7000000,0,0,0,7500,0\n"
                        "2025-01-01T00:00:10Z,7000000,75000,0,0,7500,0\n")
    args = ["compare-trajectories", nominal, proposal, "--against", directory]
    result = invoke(*args, "--frame", "EME2000")
    assert result["results"][0]["change"] == "inside_both"
    assert result["identity_basis"] == "caller_assumed" and result["proposed_id"] is None
    invoke(*args, code=2)


## @brief Compare a noncentral disk CDF against each named estimate at the same instant.
# @param tmp Temporary directory for the saved method comparison.
def probabilities(tmp):
    a, b = EXAMPLES / "A.oem", EXAMPLES / "B.oem"
    radii = ["--primary-radius-m", 2, "--secondary-radius-m", 3]
    options = [*radii, "--independent", "--methods", "foster,elrod,disk,principal_circle"]
    output = tmp / "pc"
    row = invoke("pc", a, b, *options, "--out", output)
    assert row["complete"] and row == json.loads((output / "pc.json").read_text())
    visit, = row["visits"]
    assert visit["tca_estimate_ns"] == "1735689642000000000"
    estimates = visit["estimates"]
    assert [e["method"] for e in estimates] == ["conjkit.pc." + key for key in
                                                ("foster.circle", "elrod", "disk", "principal_circle")]
    assert all(math.isclose(e["pc"], reference(), rel_tol=1e-12) for e in estimates)
    with (output / "encounters.csv").open() as f:
        assert [float(r["pc"]) for r in csv.DictReader(f)] == [e["pc"] for e in estimates]
    missing = invoke("pc", EXAMPLES / "A.csv", EXAMPLES / "B.csv", *options, code=4)
    assert not missing["complete"]
    assert all(e["pc"] is None and e["reason"] == "missing_covariance"
               for e in missing["visits"][0]["estimates"])
    yaml = invoke("pc", EXAMPLES / "encounter.yaml", "--methods", "elrod,disk")
    assert [e["method"] for e in yaml["visits"][0]["estimates"]] == [
        "conjkit.pc.elrod", "conjkit.pc.disk"]
    outside = invoke("pc", a, b, *options, "--screen-radius-m", 10, code=4)
    assert not outside["complete"] and outside["decision"] == "no_conjunction"
    assert not outside["visits"] and outside["pc_reason"] == "no_screening_visit"
    clipped = invoke("pc", a, b, *options, "--screen-radius-m", 10, "--explain",
                     "--stop", "2025-01-01T00:00:11Z", "--require-full-coverage", code=4)
    assert clipped["pc_reason"] == clipped["analysis"]["reason"] == "incomplete_screen"
    assert clipped["nominal_contact"] == clipped["decision"] == "indeterminate"
    gap = invoke("pc", a, b, *options, "--max-gap-s", 1, code=4)
    assert gap["decision"] == "indeterminate" and gap["pc_reason"] == "incomplete_screen"
    for flags in [radii, ["--independent"], [*radii, "--independent", "--methods", "elrod,"],
                  [*radii, "--independent", "--methods", "disk,conjkit.pc.disk"],
                  [*radii, "--independent", "--methods", "unknown"]]:
        invoke("pc", a, b, *flags, code=2)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        catalog(Path(directory))
        members(Path(directory))
        frames(Path(directory))
        probabilities(Path(directory))
