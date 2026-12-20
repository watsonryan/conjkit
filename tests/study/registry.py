## @file registry.py
# @brief Verify discoverability, source restrictions and the generated public method inventory.
# @author Watson
import json
from pathlib import Path
import subprocess
import sys

from check_run import require


## @brief Independently inspect every public inventory entry and both help formats.
# @param invoke Test command runner with expected process status and arguments.
def verify_inventory(invoke):
    manifest = json.loads(invoke(0, "methods", "--json").stdout)
    roster = manifest["methods"]
    require(len(roster) == len({r["id"] for r in roster}) == 55, "distinct registry identities")
    require(sum(r["native"] for r in roster) == 34 and sum(r["cli"] for r in roster) == 11,
            "native and YAML counts")
    fields = ("family", "input_kind", "option_kind", "quantity", "workspace", "comparator",
              "request_type", "settings", "sources", "selector_revision")
    for row in roster:
        name = row["id"]
        absent = [key for key in fields if key not in row]
        require(not absent, (name, absent))
        require(row["native"] == (row["adapter"] != "reference"), (name, "dispatch"))
        require(row["cli"] == bool(row["sources"]), (name, "YAML availability"))
        require(row["revision"] and name and row["family"], (name, "missing identity"))
        if not row["native"]:
            require(not row["cli"] and not row["request_type"] and row["quantity"] == "none",
                    (name, "reference has a native call"))
            require(row["comparator"] == "none" and row["option_kind"] == "unavailable",
                    (name, "reference has native controls"))
            continue
        required = fields[:-2] + ("provider", "domain", "assumptions", "budget")
        require(all(row[key] for key in required), (name, "incomplete contract"))
        expected = (["encounter_plane", "supplied_ephemerides"] if row["adapter"] == "plane"
                    else ["supplied_ephemerides"] if row["adapter"] == "ephemeris" else [])
        require(row["sources"] == expected, (name, "accepted sources"))
        require(bool(row["selector_revision"]) == (row["quantity"] == "trace"),
                (name, "selector scope"))
        if row["selector_revision"]:
            require(row["selector_revision"] == manifest["selector_revision"],
                    (name, "selector revision"))
    by_name = {r["id"]: r for r in roster}
    for method, key, expected in (
        ("sampling.disk", "comparator", "counts_and_limits"),
        ("scaling.global_bound", "comparator", "inequality"),
        ("pc.foster.square", "quantity", "square"),
        ("pc.foster.equal_area_square", "quantity", "equal_area"),
        ("ephemeris_pc.evaluate", "quantity", "history"),
        ("rates.integrate", "provider", "ballistic"),
        ("sequence.run", "provider", "disk"),
        ("hall.assess", "request_type", "hall::Encounter"),
    ):
        require(by_name["conjkit." + method][key] == expected, (method, key, expected))
    require("conjkit methods --help" in invoke(0, "--help").stdout, "method help discovery")
    help_text = invoke(0, "methods", "--help").stdout
    markdown = invoke(0, "methods", "--markdown").stdout
    for row in roster:
        for key in ("id", "revision", "quantity", "request_type", "comparator"):
            require(row[key] in help_text and row[key] in markdown, (key, row["id"]))
    docs = Path(__file__).resolve().parents[2] / "docs" / "method_inventory.md"
    require(markdown == docs.read_text(encoding="utf-8"), "regenerate docs/method_inventory.md")


if __name__ == "__main__":
    ## @brief Exercise either a build-tree or an independently installed host executable.
    # @param code Required successful status.
    # @param args Method inventory flags.
    # @return Captured standard output.
    def command(code, *args):
        output = subprocess.run([sys.argv[1], *args], text=True, capture_output=True, check=True)
        require(output.returncode == code, "output.returncode == code")
        return output

    verify_inventory(command)
    print("Verified 55 registry rows, 34 native entries, 11 YAML methods and generated inventory")
