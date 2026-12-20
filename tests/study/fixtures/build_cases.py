#!/usr/bin/env python3
## @file build_cases.py
## @brief Generate public, deterministic YAML cases with independent analytic references.
## @author Watson
import argparse
import hashlib
import json
import math
from pathlib import Path

## @brief The fixed synthetic TAI offset is valid over both the source and prediction intervals.
WINDOW = ["2025-01-01T00:00:00Z", "2025-01-01T00:00:00.004Z"]
## @brief Independent radial integral of the centered two-dimensional standard Gaussian.
CENTER = -math.expm1(-0.5)
## @brief Explicit creation, trust, receipt and exclusive expiry for generated artifacts.
ARCHIVE = {
    "producer": "CONJKIT-FIXTURE", "created_utc": "2024-12-31T23:59:50Z",
    "received_utc": "2024-12-31T23:59:55Z", "trusted_receipt": True,
    "expires_utc": "2025-01-01T00:01:00Z",
}
## @brief Comparison request without an operational policy or an invented time domain.
PLANE = """# @file plane.yaml
# @brief Three circular methods at an analytic centered Gaussian.
# @author Watson
schema: conjkit.study/v1
mode: method_comparison
source: encounter_plane
plane:
  mean_m: [0.0, 0.0]
  covariance_m2: [[100.0, 0.0], [0.0, 100.0]]
  radius_m: 10.0
methods:
  - {id: conjkit.pc.disk, required: true}
  - {id: conjkit.pc.elrod, required: true}
  - {id: conjkit.pc.foster.circle, required: true}
"""
## @brief A modeled pre-window alternative, with separate physical and screening spheres.
TRANSFER = """# @file transfer.yaml
# @brief Compare the supplied alternative against both required secondaries.
# @author Watson
schema: conjkit.study/v1
mode: pre_execution
source: supplied_ephemerides
cutoff_utc: "2024-12-31T23:59:59Z"
window_utc: ["2025-01-01T00:00:00Z", "2025-01-01T00:00:00.004Z"]
snapshot: inputs/catalog.json
time_offsets: inputs/offsets.json
pairs: affected_by_scenario
scenarios:
  - {id: coast, role: nominal, overlay: {}}
  - id: burn_A
    role: candidate
    parent: coast
    overlay: {A: inputs/A_prime.product.json}
    maneuver_history: inputs/burn_A.modeled.json
    execution_uncertainty: deterministic_for_fixture
model:
  frame: GCRF
  physical_radius_m: 1.0
  geometry: {shape: sphere, radius_m: 5.0}
  dependence: independent
  max_spacing_ns: 1000000
  max_intervals: 64
  refinement: {time_tolerance_s: 1.0e-7, max_depth: 40, max_nodes: 8191}
methods:
  - id: conjkit.ephemeris_pc.evaluate
    domain: full_window
    quantity: expected_inward_entries
    required: true
    options:
      transport: sampled
      orbital: false
      probability: count_only
      max_step_s: 1.0e-5
      max_samples: 8193
      max_nodes: 20000000
  - id: conjkit.pc.disk
    domain: qualified_local_minima
    quantity: plane_pc
    required: false
policy: policies/research_v1.json
digests:
"""


## @brief Compute a digest from the actual serialized bytes.
# @param path Input file.
# @return Lowercase SHA-256.
def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


## @brief Write a deterministic, readable fixture file independent of machine newline conventions.
# @param path Destination.
# @param value JSON document to serialize.
# @return None.
def write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(value, indent=2, sort_keys=True, allow_nan=False)
    path.write_bytes((text + "\n").encode("utf-8"))


## @brief Sample the analytic Cartesian polynomials without calling the production library.
# @param name Object designator.
# @param alternative Shift A by ten meters along y for the entire supplied window.
# @param partial Withhold the last covariance knot to exclude extrapolation over the last interval.
# @return A complete, explicitly synthetic SI product.
def product(name: str, alternative: bool = False, partial: bool = False) -> dict:
    samples = []
    for u in range(5):
        x = 12 * (u - 1) * (u - 3) if name == "B" else 6 * (u - 2) if name == "C" else 0
        vx = 24000 * (u - 2) if name == "B" else 6000 if name == "C" else 0
        dy = 10 if name == "C" or alternative else 0
        row = {
            "utc": f"2025-01-01T00:00:00.{u:03d}Z",
            "position_m": [7000000.0 + x, 7.5 * u + dy, 0.0],
            "velocity_m_s": [vx, 7500.0, 0.0],
        }
        if not (partial and u == 4):
            row["covariance_si"] = [[0.5 if i == j and i < 3 else 0.0
                                     for j in range(6)] for i in range(6)]
        samples.append(row)
    return {
        "schema": "conjkit.product/v1", "source": "synthetic", "object": name,
        "revision": 2 if alternative else 1, **ARCHIVE,
        "frame": "GCRF", "interpolation": "HERMITE", "degree": 3, "units": "SI",
        "support_utc": WINDOW, "samples": samples,
        "error": {"position_m": 0.0, "derivative_m": 0.0},
        "conditioning": f"synthetic-OD-{name}", "marginalized": ["position"],
        "perturbed": [], "canceled": False,
    }


## @brief Generate both supported case types, a missing-data control and analytic references.
# @param root Writable case directory.
# @return None.
def write_fixture(root: Path) -> None:
    root.mkdir(parents=True, exist_ok=True)
    (root / "plane.yaml").write_bytes(PLANE.encode("utf-8"))
    plane_rows = [
        dict(scenario="", primary="", secondary="", ordinal=i, quantity="plane_pc",
             method=("conjkit.pc.disk", "conjkit.pc.elrod", "conjkit.pc.foster.circle")[i],
             revision="conjkit-study-v2", expected=CENTER, absolute=0.0, relative=1e-12)
        for i in range(3)
    ]
    write_json(root / "plane.reference.json", {"schema": "conjkit.reference/v1", "rows": plane_rows})
    policy = "policies/research_v1.json"
    offsets = "inputs/offsets.json"
    history = "inputs/burn_A.modeled.json"
    overlay = "inputs/A_prime.product.json"
    write_json(root / policy, {
        "schema": "conjkit.policy/v1", "mode": "diagnostic",
        "cuts": [1e-8, 1e-7, 1e-6, 1e-4], "directions": ["planning", "post"],
    })
    write_json(root / offsets, {
        "schema": "conjkit.offsets/v1", **ARCHIVE,
        "changes": [{"effective": "2024-12-31", "tai_minus_utc_s": 37}], "end": "2025-01-02",
    })
    write_json(root / history, {
        "schema": "conjkit.maneuver/v1", "id": "burn_A", "parent": "coast",
        "object": "A", "role": "modeled_pre_window", "applied": True,
        "epoch_utc": "2024-12-31T23:59:40Z", **ARCHIVE,
    })
    write_json(root / overlay, product("A", alternative=True))
    for name in "ABC":
        write_json(root / f"inputs/{name}.product.json", product(name))
    write_json(root / "inputs/C_partial.product.json", product("C", partial=True))
    for partial in [False, True]:
        case = "partial" if partial else "transfer"
        catalog = "inputs/partial.catalog.json" if partial else "inputs/catalog.json"
        baseline = {"A": "inputs/A.product.json", "B": "inputs/B.product.json",
                    "C": "inputs/C_partial.product.json" if partial else "inputs/C.product.json"}
        write_json(root / catalog, {
            "schema": "conjkit.catalog/v1", "source": "synthetic", **ARCHIVE,
            "protected": "A", "objects": [
                {"id": i, "name": name, "product": path, "revision": 1}
                for i, (name, path) in enumerate(baseline.items(), start=1)
            ],
        })
        files = [policy, offsets, history, overlay, catalog, *baseline.values()]
        text = TRANSFER.replace("transfer.yaml", case + ".yaml").replace("inputs/catalog.json", catalog)
        text += "".join(f'  {name}: "{digest(root / name)}"\n' for name in sorted(files))
        (root / f"{case}.yaml").write_bytes(text.encode("utf-8"))
    rows = []
    for scenario, secondary, visits in [
        ("coast", "B", 2), ("coast", "C", 0), ("burn_A", "B", 0), ("burn_A", "C", 1)
    ]:
        row = dict(scenario=scenario, primary="A", secondary=secondary, ordinal=0,
                   method="conjkit.ephemeris_pc.evaluate", revision="conjkit-study-v2",
                   quantity="expected_inward_entries", expected=visits * CENTER,
                   absolute=1e-6 if visits else 1e-12, relative=0.0)
        if not visits:
            row["strict"] = True
        rows.append(row)
    write_json(root / "transfer.reference.json", {"schema": "conjkit.reference/v1", "rows": rows})


    write_executions(root)


## @brief Freeze a measured execution and a separate planning stress case with independent rosters.
# @param root Directory already containing the transfer case.
# @return None.
def write_executions(root: Path) -> None:
    plan = digest(root / "inputs/burn_A.modeled.json")
    for flown in (True, False):
        name, role = ("flown", "reconstruction") if flown else ("miss", "dispersion")
        mode = "post_execution" if flown else "pre_execution"
        kind = "supplied_reconstruction" if flown else "stress_case"
        path = f"inputs/{name}.product.json"
        record = f"inputs/{name}.history.json"
        roster = f"inputs/{name}.roster.json"
        arc = dict(product("A"), revision=3, conditioning="synthetic-" + name)
        history = dict(ARCHIVE, schema="conjkit.maneuver/v1", id=name, parent="burn_A",
                       object="A", applied=True, role="modeled_dispersion",
                       epoch_utc="2024-12-31T23:59:40Z")
        files = [path, record, roster]
        if flown:
            measurement = "inputs/A.measured.json"
            files.append(measurement)
            command = dict(ARCHIVE, command_id=9007199254740993, object="A", plan_sha256=plan,
                           epoch_utc="2024-12-31T23:59:56Z", created_utc="2024-12-31T23:59:56Z",
                           received_utc="2024-12-31T23:59:57Z")
            write_json(root / measurement, dict(command, schema="conjkit.execution/v1"))
            history.update(command, role="executed_pre_window", measurement=measurement)
            arc.update(created_utc="2024-12-31T23:59:57Z", received_utc="2024-12-31T23:59:58Z")
        else:
            history["trial_id"] = 17
        write_json(root / record, history)
        write_json(root / path, arc)
        rows = []
        for scenario, tag, parent, sha, arcs in [
            ("coast", "nominal", None, "0"*64, [f"inputs/{x}.product.json" for x in "ABC"]),
            ("burn_A", "candidate", "coast", plan, ["inputs/A_prime.product.json"]),
            (name, role, "burn_A", digest(root / record), [path]),
        ]:
            products = [dict(id=i, revision=json.loads((root / p).read_text())["revision"],
                             source=digest(root / p)) for i, p in enumerate(arcs, 1)]
            row = dict(id=scenario, role=tag, history=sha, products=products)
            if parent:
                row["parent"] = parent
            rows.append(row)
        write_json(root / roster, dict(ARCHIVE, schema="conjkit.executions/v1", protected_id=1,
                   cutoff_utc="2024-12-31T23:59:59Z", window_utc=WINDOW, cases=rows,
                   created_utc="2024-12-31T23:59:58Z", received_utc="2024-12-31T23:59:59Z"))
        case = "post" if flown else "stress"
        body = (root / "transfer.yaml").read_text().replace("transfer.yaml", case + ".yaml")
        body = body.replace("mode: pre_execution", "mode: " + mode).replace("\nmodel:", f"""
  - id: {name}
    role: {role}
    parent: burn_A
    overlay: {{A: {path}}}
    maneuver_history: {record}
    execution_uncertainty: {kind}
execution_roster: {roster}
model:""")
        body += "".join(f'  {f}: "{digest(root / f)}"\n' for f in sorted(files))
        (root / (case + ".yaml")).write_bytes(body.encode())
        if flown:
            (root / "replay.yaml").write_bytes(body.replace("post_execution", "historical_replay").encode())


## @brief Build the public study cases without a C++ binary or third-party package.
# @return None.
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    write_fixture(parser.parse_args().out)


if __name__ == "__main__":
    main()
