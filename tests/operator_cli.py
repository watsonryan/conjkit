## @file operator_cli.py
# @brief Exercise the installed analysis workflow, coverage, work limits and offline reports.
# @author Watson
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

## @brief Absolute path to the executable under test.
CLI = Path(sys.argv[1]).resolve()
## @brief Synthetic trajectory directory in the source tree.
TRACKS = Path(__file__).resolve().parents[1] / "examples" / "screen"


## @brief Check status independently of results on standard output.
# @param args Command tokens after the executable name.
# @param code Expected exit status.
# @return Completed process with captured standard streams.
def run(*args, code=0):
    p = subprocess.run([CLI, *map(str, args)], text=True, capture_output=True)
    assert p.returncode == code, (args, p.returncode, p.stdout[:500], p.stderr)
    return p


## @brief Exercise setup, saved report integrity and offline use from an empty directory.
# @param tmp Temporary parent for the starter files, demo and rendered report.
def setup(tmp):
    version = run("--version").stdout
    assert "conjkit" in version
    if sys.platform in {"linux", "darwin"}:
        assert hashlib.sha256(CLI.read_bytes()).hexdigest() in version
    starter = tmp / "starter"
    run("init", starter)
    run("init", starter, code=6)
    assert not run("screen", starter / "encounter.yaml", "--quiet").stdout
    demo = tmp / "demo"
    run("demo", "--out", demo, "--quiet")
    html = (demo / "index.html").read_text()
    report = json.loads(html.split('type="application/json">', 1)[1].split("</script>", 1)[0])
    assert report["visits"][0]["principal_sigma_m"] == [10, 10]
    scales = report["visits"][0]["sweep"]
    assert len(scales) == 33 and scales[16] == [1, report["visits"][0]["pc"]]
    assert any(row[:5] == [5, 30, 0, 0, 100] for row in report["trace"])
    assert "<script src=" not in html and "default-src 'none'" in html
    assert json.loads((demo / "screen.json").read_text())["visits"][0]["miss_m"] == 30
    run("render", demo, "--out", tmp / "report")
    assert (tmp / "report" / "index.html").is_file()
    (demo / "screen.json").write_text("{}")
    run("render", demo, "--out", tmp / "bad", code=3)
    assert not (tmp / "bad").exists()
    pc = tmp / "methods"
    run("pc", starter / "encounter.yaml", "--methods", "disk,mc", "--out", pc, "--html")
    with (pc / "encounters.csv").open() as f:
        disk, mc = csv.DictReader(f)
    assert disk["pc_method"] == "conjkit.pc.disk" and mc["pc_method"] == "conjkit.sampling.disk"
    assert int(mc["hits"]) / int(mc["trials"]) == float(mc["pc"])
    assert float(mc["lower"]) <= float(mc["pc"]) <= float(mc["upper"])
    # Preserve untrusted input labels as text across serialization and rendering.
    pair = starter / "encounter.yaml"
    name = "</script><strong>Injected</strong>"
    pair.write_text(pair.read_text().replace("SAT-A", "'" + name + "'"))
    out = tmp / "escape"
    run("screen", pair, "--out", out, "--html")
    html = (out / "index.html").read_text()
    assert name not in html
    report = json.loads(html.split('type="application/json">', 1)[1].split("</script>", 1)[0])
    assert report["objects"][0]["id"] == name


## @brief Require the whole requested interval even if the covered interval is classified.
# @param tmp Temporary parent for editable YAML settings.
def windows(tmp):
    pair = ["screen", TRACKS / "A.csv", TRACKS / "B.csv", "--screen-radius-m", 100]
    interval = ["--start", -1, "--stop", 9, "--require-full-coverage"]
    clipped = json.loads(run(*pair, *interval, "--json", code=4).stdout)
    assert clipped["begin_ns"] == "0" and clipped["end_ns"] == "9000000000"
    assert not clipped["full_coverage"] and not clipped["complete"]
    assert clipped["requested_start_ns"] == "-1000000000"
    run(*pair, "--start", 7, "--stop", 6, code=2)
    yaml = TRACKS / "encounter.yaml"
    run("screen", yaml, "--start", "2025-01-01T00:00:00Z", "--stop",
        "2025-01-01T00:01:00Z", "--require-full-coverage", code=4)
    config = tmp / "config.yaml"
    config.write_text("defaults: {screen_radius_m: 5, primary_radius_m: 2, secondary_radius_m: 3}\n"
                      "screen: {pc_method: foster}\n")
    data = json.loads(run(*pair, "--config", config, "--explain", "--json", "--quiet").stdout)
    assert data["screen_radius_m"] == 100 and data["combined_radius_m"] == 5
    assert data["pc_method"] == "conjkit.pc.foster.circle" and data["explanations"]
    assert "independent" in run(*pair, "--config", config, "--explain").stdout
    # The starter's trajectory model does not authorize local CDM estimates.
    starter = tmp / "defaults"
    run("init", starter)
    options = ["--config", starter / "conjkit.yaml", "--json"]
    a, b = starter / "A.oem", starter / "B.oem"
    assert json.loads(run("inspect", a, *options).stdout)["samples"] == 3
    assert json.loads(run("closest", a, b, *options).stdout)["miss_m"] == 30
    message = TRACKS.parent / "synthetic.cdm"
    assert not json.loads(run("cdm", message, *options).stdout)["independent"]
    history = json.loads(run("history", message, *options).stdout)
    assert not history["independent"] and history["max_gap_s"] is None
    assert json.loads(run("pc", a, b, *options).stdout)["complete"]
    members = TRACKS / "catalog"
    review = run("catalog", TRACKS / "A.csv", "--against", members, "--review", *options)
    assert json.loads(review.stdout)["sort"] == "review"
    # Pair YAML owns the physical model. Windows and method selection still apply.
    config.write_text("defaults: {screen_radius_m: 8, independent: true, method: elrod}\n"
                      "screen: {pc_method: foster}\npc: {methods: 'disk,foster'}\n"
                      "cdm: {radius_m: 30, independent: true}\n")
    settings = ["--config", config, "--json"]
    screen = run("screen", "--start", "2025-01-01T00:00:02Z", yaml, *settings)
    pair_data = json.loads(screen.stdout)
    assert pair_data["screen_radius_m"] == 100 and pair_data["pc_method"] == "conjkit.pc.disk"
    assert pair_data["begin_ns"] == "1735689639000000000" and "YAML" in screen.stderr
    assert json.loads(run("cdm", message, *settings).stdout)["rows"][0]["local_pc"] > 0
    methods = json.loads(run("pc", yaml, *settings).stdout)["methods"]
    assert methods == ["conjkit.pc.disk", "conjkit.pc.foster.circle"]
    override = run("pc", yaml, *settings, "--method", "elrod", "--quiet")
    assert json.loads(override.stdout)["methods"] == ["conjkit.pc.elrod"] and not override.stderr
    run("screen", yaml, "--screen-radius-m", 8, *settings, code=2)
    config.write_text("defaults: {methods: 'disk,elrod'}\npc: {method: foster}\n")
    assert json.loads(run("pc", yaml, *settings).stdout)["methods"] == ["conjkit.pc.foster.circle"]
    config.write_text("defaults: {independent: true}\nscreen: {independent: false}\n")
    assert json.loads(run(*pair, *settings).stdout)["dependence"] is None
    authoritative = run("screen", yaml, *settings)
    assert json.loads(authoritative.stdout)["dependence"] == "independent"
    assert "independent" in authoritative.stderr
    config.write_text("pc: {method: elrod, methods: disk}\n")
    run("pc", yaml, *settings, code=2)
    config.write_text("inspect: {independent: true}\n")
    run("inspect", a, *settings, code=2)
    config.write_text("pc: {something_unknown: false}\n")
    run("inspect", a, *settings, code=2)
    config.write_text("defaults: {mystery: 123}\n")
    run(*pair, "--config", config, code=2)


## @brief Sorting and limits may change presentation but must preserve every result.
# @param tmp Temporary parent for the serial and parallel comparison outputs.
def catalog(tmp):
    args = ["catalog", TRACKS / "A.csv", "--against", TRACKS / "catalog", "--sort", "pc",
            "--top", 1, "--independent", "--primary-radius-m", 2, "--secondary-radius-m", 3,
            "--primary-covariance", TRACKS / "A_cov.csv"]
    saved = tmp / "batch"
    serial = run(*args, "--json")
    parallel = run(*args, "--jobs", 2, "--progress", "--json", "--out", saved, "--html")
    assert "100%" in parallel.stderr and "ETA" in parallel.stderr
    assert parallel.stdout == serial.stdout
    data = json.loads(serial.stdout)
    assert [x["id"] for x in data["results"]] == ["B", "C"]
    assert data["summary"]["confirmed_visits"] == 1
    assert len(list(csv.DictReader((saved / "summary.csv").open()))) == 2
    assert (saved / "index.html").is_file()
    run("render", saved, "--out", tmp / "catalog-report")
    quiet = run(*args, "--jobs", 2, "--progress", "--quiet")
    assert not quiet.stderr and not quiet.stdout
    run(*args, "--jobs", 0, code=2)
    text = run(*args).stdout
    assert "B.csv" in text and "C.csv" not in text
    changes = ["compare-trajectories", TRACKS / "A.csv", TRACKS / "proposed.csv",
               "--against", TRACKS / "catalog", "--review", "--jobs", 2, "--json"]
    assert json.loads(run(*changes).stdout)["results"][0]["change"] == "introduced"
    short = run(*changes, "--start", 0, "--stop", 15, "--require-full-coverage", code=4)
    assert all(r["change"] == "indeterminate" for r in json.loads(short.stdout)["results"])
    clipped = json.loads(run(*changes, "--stop", 15).stdout)
    assert clipped["summary"]["clipped_members"] == 2
    assert {r["change"] for r in clipped["results"]} == {"introduced", "removed"}
    limits = ["catalog", TRACKS / "proposed.csv", "--against", TRACKS / "catalog",
              "--compute-pc", "never", "--start", 4, "--stop", 5, "--top", 1]
    assert "C.csv" in run(*limits).stdout
    assert json.loads(run(*limits, "--json").stdout)["summary"]["unresolved_visits"] == 1
    assert "Provide physical radii" in run(*args[:4], "--explain").stdout


## @brief Distinguish window methods from local estimates when no visit qualifies.
def no_visits():
    options = ["pc", TRACKS / "A.oem", TRACKS / "B.oem", "--primary-radius-m", 2,
               "--secondary-radius-m", 3, "--independent", "--screen-radius-m", 20]
    assert "No screening visit" in run(*options, "--method", "mc", "--trials", 10, code=4).stdout
    assert "pc_reason" not in json.loads(run(*options, "--method", "ephemeris", "--json").stdout)


## @brief Check that advice follows the kind of failure and not a word in its message.
# @param tmp Temporary parent for a directory that already exists.
def advice(tmp):
    pair = [TRACKS / "A.oem", TRACKS / "B.oem"]
    screen = ["screen", *pair, "--screen-radius-m", 100]

    def explain(*args, code):
        return json.loads(run(*args, "--explain", code=code).stderr)["advice"]

    # An invalid option value is a usage error, whatever the option is called.
    usage = explain(*screen, "--covariance-policy", "bogus", code=2)
    assert "--help" in usage and "bracketing" not in usage, usage
    assert usage == explain(*screen, "--compute-pc", "always", code=2)
    # A covariance series that cannot be applied is a covariance problem.
    replaced = explain(*screen, "--primary-covariance", TRACKS / "A_cov.csv", code=2)
    assert "bracketing covariance" in replaced, replaced
    assert "physical radii" in explain("screen", *pair, code=2)
    assert "physical radii" in explain("screen", *pair, "--screen-radius-m", 1,
                                       "--primary-radius-m", 2, "--secondary-radius-m", 3,
                                       "--independent", code=2)
    missing = explain("screen", TRACKS / "missing.oem", pair[1], "--screen-radius-m", 100, code=3)
    assert "file exists" in missing, missing
    taken = tmp / "taken"
    taken.mkdir()
    assert "new directory" in explain(*screen, "--out", taken, code=6)


if __name__ == "__main__":
    no_visits()
    with tempfile.TemporaryDirectory() as directory:
        for check in (setup, windows, catalog, advice):
            check(Path(directory))
