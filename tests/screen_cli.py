## @file screen_cli.py
# @brief Exercise the public pair command on independent geometry and probability references.
# @author Watson
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


## @brief Noncentral chi-square CDF using the Poisson expansion for a 30 m offset.
# @details Relative variance 100 m², disk radius 5 m. Neither plane projection nor quadrature
# is shared with Conjkit. The neglected Poisson tail at 100 terms is below 1e-90.
def reference():
    with localcontext() as ctx:
        ctx.prec = 60
        a, b = Decimal("4.5"), Decimal("0.125")
        mass = Decimal(0)
        weight, term = (-a).exp(), (-b).exp()
        complement = term
        for k in range(1, 101):
            mass += weight * (1 - complement)
            weight *= a / k
            term *= b / k
            complement += term
        return float(mass)


## @brief Verify the user-facing path from two files to every saved representation.
# @param cli Absolute path of the built or relocated CLI.
# @param tmp Temporary working directory outside the example and installation.
def check(cli, tmp):
    src = Path(__file__).resolve().parents[1] / "examples" / "screen"
    a, b = src / "A.csv", src / "B.csv"
    ao, bo = src / "A.oem", src / "B.oem"
    ca, cb = src / "A_cov.csv", src / "B_cov.csv"
    case = src / "encounter.yaml"
    radii = ["--primary-radius-m", 2, "--secondary-radius-m", 3]
    sphere = ["--screen-radius-m", 100]
    settings = [*sphere, *radii, "--independent"]
    cov = ["--primary-covariance", ca, "--secondary-covariance", cb]
    expected = reference()

    def invoke(*args, code=0):
        result = subprocess.run([cli, "screen", *map(str, args), "--json"], cwd=tmp,
                                text=True, capture_output=True, check=False)
        assert result.returncode == code, (args, result.returncode, result.stderr, result.stdout)
        return json.loads(result.stdout or result.stderr)

    saved = tmp / "report"
    row = invoke(case, "--out", saved)
    assert row["decision"] == "conjunction" and row["complete"]
    assert row["nominal_contact"] == "separated" and row["combined_radius_m"] == 5
    assert row["frame"] == "GCRF" and row["time_basis"] == "TAI_1970"
    assert row["begin_ns"] == "1735689637000000000"
    assert row == json.loads((saved / "screen.json").read_text())
    assert len(row["visits"]) == 1
    visit = row["visits"][0]
    assert visit["confirmed"] and math.isclose(visit["miss_m"], 30, rel_tol=1e-12)
    assert math.isclose(visit["surface_clearance_m"], 25, rel_tol=1e-12)
    assert visit["relative_velocity_mps"] == [0, 0, 100]
    assert math.isclose(visit["pc"], expected, rel_tol=1e-12)
    utc = visit["tca_utc"]
    assert utc[0] <= "2025-01-01T00:00:05.000000000Z" <= utc[1]
    assert visit["tca_estimate_utc"] == "2025-01-01T00:00:05.000000000Z"
    assert visit["tca_estimate_ns"] == "1735689642000000000"
    with (saved / "encounters.csv").open() as f:
        entry, = csv.DictReader(f)
        assert float(entry["pc"]) == visit["pc"] and entry["tca_lo_ns"] == visit["tca_ns"][0]
    assert ET.parse(saved / "range.svg").getroot().tag.endswith("svg")
    hashes = json.loads((saved / "checksums.json").read_text())
    assert set(hashes) == {"screen.json", "encounters.csv", "range.svg"}
    for path, digest in hashes.items():
        assert hashlib.sha256((saved / path).read_bytes()).hexdigest() == digest
    invoke(case, "--out", saved, code=6)

    for method, key in [("disk", "disk"), ("elrod", "elrod"), ("foster", "foster.circle"),
                        ("principal_circle", "principal_circle")]:
        value = invoke(a, b, *settings, *cov, "--pc-method", method, "--compute-pc", "required")
        assert value["pc_method"] == "conjkit.pc." + key
        assert math.isclose(value["visits"][0]["pc"], expected, rel_tol=1e-12)
    # Both objects have 50 m² along the nominal miss. The perpendicular variance
    # can be positive below the PcCircle floor, or exactly zero on both objects.
    thin = tmp / "thin.csv"
    thin_pair = [a, b, *settings, "--primary-covariance", thin, "--secondary-covariance", thin]
    args = [*thin_pair, "--compute-pc", "required"]
    for yy in (1e-10, 0):
        thin.write_text("t_s,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\n"
                        f"0,50,0,0,{yy},0,50\n10,50,0,0,{yy},0,50\n")
        for method in ("principal_circle", "foster"):
            row = invoke(*args, "--pc-method", method)
            visit = row["visits"][0]
            audit = visit["covariance"]
            assert audit["policy"] == "cara" and audit["remediated"]
            assert audit["positive_definite"] == (yy > 0)
            assert audit["original_variances_m2"] == [100., 2*yy]
            assert audit["adjusted_variances_m2"] == [100., 2.5e-7]
            assert audit["floor_m2"] == 2.5e-7
            # Independent 1D Gaussian limit with a first-order correction for Y variance.
            normal = lambda x: math.exp(-x*x/2)/math.sqrt(2*math.pi)
            line = (math.erfc(2.5/math.sqrt(2)) - math.erfc(3.5/math.sqrt(2))) / 2
            corrected = line - 2.5e-7 * (normal(2.5) + normal(3.5)) / 100
            assert math.isclose(visit["pc"], corrected, rel_tol=1e-12)
            strict = invoke(*args, "--pc-method", method, "--covariance-policy", "strict", code=4)
            assert strict["visits"][0]["pc"] is None
    # The raw disk sees the singular plane unchanged. Each named estimate
    # handles that same plane independently, with its own recorded policy.
    saved_pc = tmp / "thin-comparison"
    compared = subprocess.run(
        [cli, "pc", *map(str, thin_pair), "--methods", "foster,elrod,disk,principal_circle",
         "--out", saved_pc, "--json"], text=True, capture_output=True, cwd=tmp)
    assert compared.returncode == 4, (compared.stderr, compared.stdout[:400])
    estimates = json.loads(compared.stdout)["visits"][0]["estimates"]
    assert estimates[2]["pc"] is None and estimates[2]["covariance"] is None
    for i in (0, 1, 3):
        assert math.isclose(estimates[i]["pc"], corrected, rel_tol=1e-12)
        assert estimates[i]["covariance"]["remediated"]
    with (saved_pc / "encounters.csv").open() as f:
        rows = list(csv.DictReader(f))
        assert len(rows) == 4 and all(None not in row for row in rows)
        assert float(rows[0]["floor_m2"]) == float(rows[0]["adjusted_minor_m2"]) == 2.5e-7
        assert rows[0]["covariance_policy"] == "cara" and rows[2]["floor_m2"] == ""
    # A deterministic coordinate cannot have a nonzero covariance with another axis.
    thin.write_text(thin.read_text().replace(",50,0,0,0,0,50", ",50,0.01,0,0,0,50"))
    invalid = invoke(*args, "--pc-method", "foster", code=4)
    assert invalid["visits"][0]["pc_reason"] == "invalid_covariance"
    # Removing primary Z variance leaves a nonsingular XY projection. The source
    # checks for disk and Monte Carlo must survive changes in the method list.
    thin.write_text("t_s,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\n"
                    "0,36,0,0,36,0,0\n10,36,0,0,36,0,0\n")
    for names in ("disk", "mc", "disk,foster", "foster,disk", "foster,mc", "mc,disk,foster"):
        options = [a, b, *settings, "--primary-covariance", thin, "--secondary-covariance", cb]
        comparison = subprocess.run(
            [cli, "pc", *map(str, options), "--methods", names, "--json"],
            text=True, capture_output=True, cwd=tmp)
        assert comparison.returncode == 4, (names, comparison.returncode, comparison.stderr)
        report = json.loads(comparison.stdout)
        for estimate in report["visits"][0]["estimates"]:
            if estimate["method"] == "conjkit.pc.disk":
                assert estimate["pc"] is None and estimate["reason"] == "invalid_covariance"
            else:
                assert math.isclose(estimate["pc"], expected, rel_tol=1e-12)
        if "mc" in names:
            sample = report["analysis"]["local"][0]["monte_carlo"]
            assert sample["fraction"] is None and sample["reason"] == "invalid_covariance"
    # A separate six-state series on a different grid, with SI variances in the lower triangle.
    full = tmp / "full.csv"
    header = [f"c{i}{j}" for i in range(1, 7) for j in range(1, i+1)]
    values = [36 if key in ("c11", "c22", "c33") else int(key[1] == key[2]) for key in header]
    with full.open("w") as f:
        w = csv.writer(f)
        w.writerow(["t_s", *header])
        for t in [1, 9]:
            w.writerow([t, *values])
    inline = tmp / "inline.csv"
    inline.write_text("\n".join(line + (",xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2"
                      if line.startswith("t_s") else ",64,0,0,64,0,64")
                      for line in b.read_text().splitlines() if not line.startswith("#")))
    v = invoke(a, inline, *settings, "--primary-covariance", full)["visits"][0]
    assert math.isclose(v["pc"], expected, rel_tol=1e-12)
    invoke(a, inline, *settings, *cov, code=2)

    # XML and a separately timed covariance series give the same state as the KVN primary.
    xml, unc = tmp / "a.xml", tmp / "a-cov.csv"
    epoch = "2025-01-01T00:00:"
    xml.write_text(f"""<oem id="CCSDS_OEM_VERS" version="2.0">
<header><CREATION_DATE>{epoch}00</CREATION_DATE><ORIGINATOR>TEST</ORIGINATOR></header>
<body><segment><metadata><OBJECT_NAME>A</OBJECT_NAME><OBJECT_ID>2025-001A</OBJECT_ID>
<CENTER_NAME>EARTH</CENTER_NAME><REF_FRAME>GCRF</REF_FRAME>
<TIME_SYSTEM>UTC</TIME_SYSTEM><START_TIME>{epoch}00</START_TIME>
<STOP_TIME>{epoch}10</STOP_TIME></metadata><data>
""" + "".join(f"""<stateVector><EPOCH>{epoch}{t:02}</EPOCH>
<X units="km">7000</X><Y units="km">{7.5*t}</Y><Z units="km">0</Z>
<X_DOT units="km/s">0</X_DOT><Y_DOT units="km/s">7.5</Y_DOT>
<Z_DOT units="km/s">0</Z_DOT></stateVector>
""" for t in (0, 4, 10)) + "</data></segment></body></oem>")
    unc.write_text(f"utc,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\n"
                   f"{epoch}01Z,36,0,0,36,0,36\n{epoch}09Z,36,0,0,36,0,36\n")
    x = invoke(xml, bo, *settings, "--primary-covariance", unc)["visits"][0]
    assert math.isclose(x["pc"], expected, rel_tol=1e-12)
    absolute = tmp / "b-tai.csv"
    absolute.write_text("tai_ns,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
                        "1735689637000000000,7000030,0,-500,0,7500,100\n"
                        "1735689647000000000,7000030,75000,500,0,7500,100\n")
    mixed = invoke(ao, absolute, *settings)
    assert mixed["visits"][0]["pc_reason"] == "missing_covariance"
    assert math.isclose(mixed["visits"][0]["miss_m"], 30, rel_tol=1e-12)

    # A seconds-only track has a different origin convention. UTC spans include leap seconds.
    before, after = "2016-12-31T23:59:59Z", "2017-01-01T00:00:01Z"
    before_csv, after_csv = tmp / "first.csv", tmp / "second.csv"
    for filename, x in [(before_csv, 7000000), (after_csv, 7001000)]:
        filename.write_text(f"utc,x_m,y_m,z_m\n{before},{x},0,0\n{after},{x},22500,0\n")
    leap = invoke(before_csv, after_csv, *sphere)
    assert int(leap["end_ns"]) - int(leap["begin_ns"]) == 3000000000
    assert leap["decision"] == "no_conjunction"

    # Two visits from z(t) = 100(t-2)(t-8) require separate probability estimates.
    passes = tmp / "passes.csv"
    passes.write_text("t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
                      "0,7000030,0,1600,0,7500,-1000\n10,7000030,75000,1600,0,7500,1000\n")
    visits = invoke(a, passes, *settings, *cov)["visits"]
    assert [v["tca_estimate_ns"] for v in visits] == ["2000000000", "8000000000"]
    assert all(math.isclose(v["pc"], expected, rel_tol=1e-12) for v in visits)

    # A physical contact decision is separate from screening and Pc.
    assert invoke(a, b, "--screen-radius-m", 20)["decision"] == "no_conjunction"
    assert invoke(a, b, *sphere, "--primary-radius-m", 20, "--secondary-radius-m", 15)[
        "nominal_contact"] == "contact"
    gap = invoke(a, b, *sphere, "--max-gap-s", 5, code=4)
    assert gap["decision"] == "indeterminate" and gap["gaps"][0]["reason"] == "spacing_limit"
    # An unrelated missing span prevents full classification, but the earlier visit
    # is enclosed by outside cells on both sides and has its own covariance coverage.
    late_a, late_b = tmp / "late-a.csv", tmp / "late-b.csv"
    late_a.write_text(a.read_text().rstrip() + "\n30,7000000,225000,0,0,7500,0\n")
    late_b.write_text(b.read_text().rstrip() + "\n30,7000030,225000,2500,0,7500,100\n")
    partial = invoke(late_a, late_b, *settings, *cov, "--max-gap-s", 10, code=4)
    assert partial["decision"] == "conjunction" and not partial["complete"]
    earlier = partial["visits"][0]
    assert earlier["tca_ns"] and math.isclose(earlier["pc"], expected, rel_tol=1e-12), earlier
    # A gap starting inside the visit does not support an isolated local minimum.
    late_a.write_text(a.read_text().split("10,7000000")[0] + "6,7000000,45000,0,0,7500,0\n"
                      "30,7000000,225000,0,0,7500,0\n")
    clipped = invoke(late_a, late_b, "--screen-radius-m", 200, "--max-gap-s", 10, code=4)
    assert clipped["visits"][0]["tca_ns"] is None
    missing = invoke(a, b, *settings, "--compute-pc", "required", "--out", tmp / "missing", code=4)
    assert missing["screen_complete"] and not missing["complete"]
    assert missing["visits"][0]["pc_reason"] == "missing_covariance"
    assert "Incomplete" in "".join(ET.parse(tmp / "missing" / "range.svg").getroot().itertext())
    # The observed 30 m miss proves a visit, but the missing second could hide physical contact.
    strict = invoke(a, b, *settings, "--stop", 11, "--require-full-coverage", code=4)
    assert not strict["screen_complete"] and strict["decision"] == "conjunction"
    assert strict["nominal_contact"] == "indeterminate"
    overlap = invoke(a, b, *settings, "--stop", 11, "--out", tmp / "overlap")
    assert overlap["complete"] and not overlap["full_coverage"] and overlap["nominal_contact"] == "separated"
    assert "clipped" in "".join(ET.parse(tmp / "overlap" / "range.svg").getroot().itertext())
    assert invoke(ao, bo, *radii, *sphere)["visits"][0]["pc_reason"] == "missing_dependence"
    assert invoke(ao, bo, *settings, "--compute-pc", "never")["visits"][0]["pc"] is None
    for args in [(a, bo, *sphere), (a, b, *sphere, *sphere), (a, b, *settings, "--pc-method", "bad"),
                 (a, b, *radii, "--screen-radius-m", 4), (a, b, *sphere, "--max-gap-s", "NaN"),
                 (ao, bo, *sphere, "--frame", "EME2000"), (ao, ao, *sphere), (a, a, *sphere),
                 (ao, bo, *sphere, "--primary-covariance", ca)]:
        invoke(*args, code=2)

    # Both named radii are looked up relative to the YAML, independent of the current directory.
    (tmp / "radii.yaml").write_text("objects: [{id: A, radius_m: 2}, {id: B, radius_m: 3}]\n")
    config = tmp / "pair.yaml"
    config.write_text(f"""catalog: radii.yaml
objects:
  - {{id: A, ephemeris: "{a}", covariance: "{ca}"}}
  - {{id: B, ephemeris: "{b}", covariance: "{cb}"}}
screening: {{radius_m: 100}}
assessment: {{pc_method: elrod, dependence: independent, compute_pc: required}}
""")
    assert invoke(config)["pc_method"] == "conjkit.pc.elrod"
    thin.write_text("t_s,xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2\n"
                    "0,50,0,0,0,0,50\n10,50,0,0,0,0,50\n")
    config.write_text(config.read_text().replace(str(ca), str(thin)).replace(str(cb), str(thin))
                      .replace("elrod", "foster"))
    policy = tmp / "policy.yaml"
    policy.write_text("defaults: {covariance_policy: strict}\n")
    strict = invoke(config, "--config", policy, code=4)
    assert strict["covariance_policy"] == "strict" and strict["visits"][0]["pc"] is None
    assert invoke(config, "--config", policy, "--covariance-policy", "cara")["complete"]
    config.write_text(config.read_text() + "screening: {radius_m: 10}\n")
    assert "duplicate_key" in invoke(config, code=2)["error"]


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        check(Path(sys.argv[1]).resolve(), Path(directory))
