## @file trajectory_mc_cli.py
# @brief Check external paired realizations against analytic physical contact events.
# @author Watson
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


## @brief Run the public ensemble interface with a 5 m combined radius.
# @param manifest YAML file listing one primary and secondary path per trial.
# @param args Additional CLI tokens.
# @param code Expected exit status.
# @return Parsed report for completed and incomplete runs.
def run(manifest, *args, code=0):
    command = [sys.argv[1], "pc", manifest, "--method", "ensemble", "--primary-radius-m", "2",
               "--secondary-radius-m", "3", "--json", *map(str, args)]
    p = subprocess.run(command, capture_output=True, text=True)
    assert p.returncode == code, (command, p.returncode, p.stderr, p.stdout)
    if code != 2:
        return json.loads(p.stdout)


## @brief Rebuild an offline report only from intact published data.
# @param saved Output directory containing the saved trial results.
# @param row Report returned by the original command.
def check_report(saved, row):
    html = (saved / "index.html").read_text()
    payload = html.split('type="application/json">', 1)[1].split("</script>", 1)[0]
    assert json.loads(payload) == row and row["schema"] == "conjkit.trajectory-mc/v1"
    target = saved.with_name("view")
    command = [sys.argv[1], "render", saved, "--out"]
    subprocess.run([*command, target], check=True)
    assert (target / "index.html").read_text() == html
    (saved / "summary.csv").write_text("modified\n")
    invalid = saved.with_name("invalid")
    failed = subprocess.run([*command, invalid], text=True, capture_output=True)
    assert failed.returncode == 3 and "checksum mismatch" in failed.stderr and not invalid.exists()


## @brief Count one hit per coupled draw, including contacts strictly between knots.
# @param root Temporary directory for relative input paths and a published report.
def check(root):
    # Relative z = 100(t-2)(t-8) at 4 m lateral separation gives two contacts.
    # At 6 m, the second draw misses even at z = 0. Swapping secondaries misses both.
    for name, x, z0, v0, z1, v1 in [
        ("a", 7000000, 0, 0, 0, 0), ("b", 7000004, 1600, -1000, 1600, 1000),
        ("c", 7000100, 0, 0, 0, 0), ("d", 7000106, -500, 100, 500, 100),
    ]:
        (root / f"{name}.csv").write_text(
            "t_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps\n"
            f"0,{x},0,{z0},0,7500,{v0}\n10,{x},75000,{z1},0,7500,{v1}\n")
    manifest = root / "trials.yaml"
    pair = ("trials:\n  - {id: drawA, primary: a.csv, secondary: b.csv}\n"
            "  - {id: drawB, primary: c.csv, secondary: d.csv}\n")
    manifest.write_text(pair)
    saved = root / "results"
    row = run(manifest, "--out", saved, "--html")
    assert row == json.loads((saved / "pc.json").read_text())
    check_report(saved, row)
    assert row["time_basis"] == "elapsed"
    assert row["complete"] and row["trials"] == 2 and row["hits"] == 1
    assert row["fraction"] == .5 and row["interval"] is None and row["reason"] is None
    assert [(r["id"], r["hit"]) for r in row["results"]] == [("drawA", True), ("drawB", False)]
    # Invert the two binomial tails for one hit in two independent trials.
    lo, hi = run(manifest, "--iid")["interval"]
    assert math.isclose(lo, 1 - math.sqrt(.975), abs_tol=1e-12, rel_tol=0)
    assert math.isclose(hi, math.sqrt(.975), abs_tol=1e-12, rel_tol=0)
    assert run(manifest, "--start", 4, "--stop", 6)["fraction"] == 0
    assert run(manifest, "--start", 2, "--stop", 3)["fraction"] == .5

    for invalid in (pair.replace("drawB", "drawA"), pair.replace("c.csv", "b.csv"),
                    pair.replace("c.csv", "./a.csv").replace("d.csv", "b.csv")):
        manifest.write_text(invalid)
        run(manifest, code=2)

    manifest.write_text(pair.replace("b.csv", "missing.csv"))
    missing = run(manifest, code=4)
    assert missing["fraction"] is None and missing["trials"] == 2
    assert [trial["hit"] for trial in missing["results"]] == [None, False]

    # One short source must leave the full-window fraction unavailable.
    manifest.write_text(pair)
    short = root / "d.csv"
    short.write_text(short.read_text().replace("10,7000106,75000,500", "9,7000106,67500,400"))
    for window in [(), ("--start", 0, "--stop", 10)]:
        partial = run(manifest, "--iid", *window, code=4)
        assert not partial["complete"] and partial["reason"] and partial["trials"] == 2
        assert partial["fraction"] is None and partial["interval"] is None
        assert [trial["hit"] for trial in partial["results"]] == [True, None]
    assert run(manifest, "--start", 0, "--stop", 9)["fraction"] == .5
    # Even if the two files in each trial agree, the trial windows must also agree.
    other = root / "c.csv"
    other.write_text(other.read_text().replace("10,7000100,75000", "9,7000100,67500"))
    assert run(manifest, code=4)["fraction"] is None

    # Matching numeric times cannot make an elapsed clock absolute.
    for file in (short, other):
        absolute = file.read_text().replace("t_s,", "tai_ns,").replace("\n9,", "\n10000000000,")
        file.write_text(absolute.replace("67500", "75000").replace(",400,", ",500,"))
    run(manifest, code=2)

    # In the second draw the same secondary passes at 4 m instead of 30 m.
    source = Path(__file__).resolve().parents[1] / "examples" / "screen"
    for name in ("A", "B"):
        (root / f"{name}.oem").write_bytes((source / f"{name}.oem").read_bytes())
    proposal = root / "variant.oem"
    proposal.write_text((root / "B.oem").read_text().replace("7000.03", "7000.004"))
    manifest.write_text("trials:\n  - {id: one, primary: A.oem, secondary: B.oem}\n"
                        "  - {id: two, primary: A.oem, secondary: variant.oem}\n")
    absolute = run(manifest)
    assert absolute["fraction"] == .5 and absolute["time_basis"] == "TAI_1970"
    proposal.write_text(proposal.read_text().replace("2025-001B", "2025-001C"))
    run(manifest, code=2)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        check(Path(directory))
