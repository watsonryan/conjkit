## @file check_inputs.py
# @brief Reject malformed or misbound case documents before invoking an estimator.
# @author Watson
import json
import re

from .build_cases import CENTER, digest


## @brief Exercise strict scalar types, mapping keys and semantic source validation.
# @param cases Public generated study directory.
# @param invoke Process helper asserting the exact command exit status.
def exercise_inputs(cases, invoke):
    plane = (cases / "plane.yaml").read_text(encoding="utf-8")
    transfer = (cases / "transfer.yaml").read_text(encoding="utf-8")
    target = cases / "input-mutation.yaml"

    def verify(document, expected, reason):
        target.write_text(document, encoding="utf-8")
        result = invoke(expected, "validate", target, "--json")
        failure = result.stdout + result.stderr
        if reason and (reason not in failure or not re.search(r":\d+:\d+", failure)):
            raise AssertionError((expected, reason, failure))

    for old, replacement, reason in [
        ("conjkit.pc.disk", "Pc2D_Hall", "reference_only"),
        ("conjkit.pc.disk", "conjkit.hall.two_dimensional", "wrong_input"),
        ("conjkit.pc.disk", "unknown", "unknown_method"),
        ("conjkit.pc.disk", "Conjkit.pc.disk", "unknown_method"),
        ("conjkit.pc.disk", "conjkit.pc.disk, revision: test", "wrong_revision"),
        ("required: true", "required: true, required: false", "duplicate_key"),
        ("required: true", "required: yes", "expected_boolean"),
        ("required: true", 'required: "true"', "expected_boolean"),
        ("radius_m: 10.0", 'radius_m: "10.0"', "invalid_number"),
        ("radius_m: 10.0", "radius_m: 10.0\n  radius_m: 11.0", "duplicate_key"),
        ("radius_m: 10.0", "radius_m: .nan", "invalid_number"),
        ("radius_m: 10.0", "radius_m: .inf", "invalid_number"),
        ("radius_m: 10.0", "radius_m: 1e9999", "invalid_number"),
        ("radius_m: 10.0", "radius_m: 1e-9999", "invalid_number"),
        ("radius_m: 10.0", "radius_m: !vendor 3", "unsupported_tag"),
        ("radius_m: 10.0", "radius_m: &bad 3", "unsupported_anchor"),
        ("10.0", "&bad 10.0", "unsupported_anchor"),
        ("mean_m:", "unexpected:", "unknown_field"),
        ("mean_m:", "<<:", "invalid_mapping_key"),
        ("mean_m:", "location_m:", "unknown_field"),
        ("mean_m: [0.0, 0.0]", "mean_m: [0.0]", "invalid_dimension"),
        ("[100.0, 0.0]", "[100.0, 0.1]", "invalid_covariance"),
        ("[100.0, 0.0]", "[0.0, 0.0]", "invalid_covariance"),
        ("[[100.0, 0.0], [0.0, 100.0]]", "[[2.0, 2.0], [2.0, 2.0]]", "invalid_covariance"),
        ("conjkit.pc.foster.circle", "conjkit.pc.foster.circle, options: {relative_tolerance: 1}",
         "invalid_tolerance"),
        ("conjkit.pc.elrod", "conjkit.pc.elrod, options: {order: 5, max_order: 5}", "invalid_integer"),
        ("conjkit.pc.elrod", "conjkit.pc.elrod, options: {covariance_policy: clip}", "unsupported_value"),
        ("conjkit.pc.elrod", "conjkit.pc.elrod, options: {covariance_policy: strict, minimum_variance_m2: 1}",
         "conflicting_covariance_policy"),
        ("methods:", "budget: {max_requests: 2}\nmethods:", "invalid_request_count"),
    ]:
        if old not in plane:
            raise AssertionError(old)
        verify(plane.replace(old, replacement, 1), 2, reason)

    for old, replacement, reason in [
        ("max_step_s: 1.0e-5", "max_step_s: 0.0", "invalid_number"),
        ("max_nodes: 8191", "max_nodes: 0", "invalid_integer"),
        ("max_depth: 40", "max_depth: 49", "invalid_integer"),
        ("max_spacing_ns: 1000000", "max_spacing_ns: 1e6", "invalid_integer"),
        ("radius_m: 5.0", "radius_m: 0.1", "undersized_screen"),
        ("orbital: false", "orbital: true", "unsupported_option"),
        ("transport: sampled", "transport: cara", "unsupported_option"),
        ("transport: sampled", "transport: sampled\n      covariance_policy: strict", "unsupported_option"),
        ("parent: coast", "parent: burn_A", "invalid_lineage"),
        ("parent: coast", "parent: coast\n    apply_delta_v: true", "unknown_field"),
        ("id: burn_A", "id: coast", "duplicate_scenario"),
        ("overlay: {A:", "overlay: {UNKNOWN:", "invalid_overlay"),
        ("frame: GCRF", "frame: EME2000", "frame_mismatch"),
        ("23:59:59Z", "23:59:54Z", "invalid_clock"),
        ("expected_inward_entries", "plane_pc", "unsupported_value"),
        ("23:59:59Z", "23:59:59", "invalid_utc"),
        ("23:59:59Z", "23:59:59.1234567890Z", "invalid_utc"),
        ("23:59:59Z", "23:59:60Z", "invalid_utc"),
        ("2024-12-31T23:59:59Z", "2024-366T23:59:59Z", "invalid_utc"),
        ("23:59:59Z", "23:59:59+00:00", "invalid_utc"),
        ("conjkit.pc.disk", "conjkit.hall.two_dimensional", "wrong_input"),
        ("id: coast", "id: TRUE", "expected_string"),
        ("id: coast", "id: 0xA", "expected_string"),
        ("id: coast", "id: .NaN", "expected_string"),
    ]:
        if old not in transfer:
            raise AssertionError(old)
        verify(transfer.replace(old, replacement, 1), 2, reason)

    verify(transfer.replace("23:59:59Z", "23:59:59.123456789Z"), 0, None)
    verify(plane.replace("conjkit.pc.elrod", "conjkit.pc.elrod, options: {order: 5, max_order: 6}"),
           0, None)
    for identity, quantity in [
        ("conjkit.sampling.disk", "sample_fraction"),
        ("conjkit.scaling.global_bound", "upper_bound"),
        ("Pc2D_Hall", "unavailable"),
    ]:
        text = transfer.replace("conjkit.pc.disk", identity)
        if quantity == "sample_fraction":
            text = text.replace("required: false", "required: false\n"
                                "    options: {seed: 7, trials: 5, confidence: 0.95}")
            text = text.replace("methods:", "budget: {max_trials: 100}\nmethods:")
        verify(text, 2, "unsupported_value")
        if quantity == "unavailable":
            text = text.replace("qualified_local_minima", "full_window")
            verify(text, 2, "unsupported_value")
        verify(text.replace("quantity: plane_pc", "quantity: " + quantity), 0, None)

    def revise(changes, expected, reason, document=transfer):
        # Keep the digest set internally consistent while changing the actual archive.
        original_files = {}
        text = document
        try:
            for name, change in changes:
                path = cases / "inputs" / name
                original_files[path] = path.read_bytes()
                pin = digest(path)
                data = json.loads(original_files[path])
                change(data)
                path.write_text(json.dumps(data), encoding="utf-8")
                text = text.replace(pin, digest(path))
            verify(text, expected, reason)
        finally:
            for path, raw in original_files.items():
                path.write_bytes(raw)

    revise([("burn_A.modeled.json", lambda row: row.update(parent="E1"))],
           0, None, transfer.replace("coast", "E1"))
    verify(transfer.replace("id: coast", "id: 1e-5"), 2, "expected_string")
    revise([("A.product.json", lambda row: row.update(revision=3)),
            ("catalog.json", lambda row: row["objects"][0].update(revision=3))],
           2, "invalid_lineage")
    for name, key, value, reason in [
        ("A_prime.product.json", "created_utc", "2024-12-31T23:59:49Z", "invalid_lineage"),
        ("A_prime.product.json", "received_utc", "2024-12-31T23:59:54Z", "invalid_lineage"),
        ("burn_A.modeled.json", "received_utc", "2024-12-31T23:59:58Z", "invalid_lineage"),
        ("A_prime.product.json", "producer", "  ", "expected_string"),
        ("A_prime.product.json", "conditioning", "  ", "expected_string"),
        ("burn_A.modeled.json", "epoch_utc", "2025-01-01T00:00:00Z", "invalid_maneuver_history"),
        ("A_prime.product.json", "received_utc", "2024-12-31T23:59:59Z", None),
        ("burn_A.modeled.json", "epoch_utc", "2024-12-31T23:59:59.1Z", None),
    ]:
        revise([(name, lambda row: row.update({key: value}))], 2 if reason else 0, reason)

    product = cases / "inputs/C.product.json"
    original = product.read_bytes()
    pin = digest(product)
    try:
        for name, alter, reason in [
            ("source", "unspecified", "unsupported_value"),
            ("perturbed", ["position"], "duplicate_uncertainty"),
            ("received_utc", "2024-12-31T23:59:49Z", "invalid_clock"),
            ("expires_utc", "2024-12-31T23:59:59Z", "expired_input"),
            ("trusted_receipt", False, "untrusted_receipt"),
        ]:
            data = json.loads(original)
            data[name] = alter
            product.write_text(json.dumps(data), encoding="utf-8")
            verify(transfer.replace(pin, digest(product)), 3 if name == "trusted_receipt" else 2,
                   reason)
        data = json.loads(original)
        data["samples"][0]["covariance_si"][1][1] = -1.0
        product.write_text(json.dumps(data), encoding="utf-8")
        verify(transfer.replace(pin, digest(product)), 2, "invalid_covariance")
        verify(transfer, 3, "digest_mismatch")
        # Withhold only the velocity blocks on C. The centered disk visit remains computable.
        data = json.loads(original)
        for knot in data["samples"]:
            knot["covariance_si"] = [row[:3] for row in knot["covariance_si"][:3]]
        product.write_text(json.dumps(data), encoding="utf-8")
        verify(transfer.replace(pin, digest(product)), 0, None)
        output = cases.parent / "position-only"
        invoke(4, "run", target, "--out", output)
        rows = [json.loads(line) for line in (output / "results.jsonl").read_text().splitlines()]
        counts = [r for r in rows if r["required"] and r["secondary"] == "C"]
        if len(counts) != 2 or not all(
                r["status"] == "missing_velocity_covariance" and r["value"] is None and
                r["missing"] == len(r["segments"]) == 4 and all(
                    s["covariance_mismatch"] == [False, True] and s["status_code"] == 15
                    for s in r["segments"]) for r in counts):
            raise AssertionError(counts)
        disk, = [r for r in rows if r["secondary"] == "C" and r["visit"] is not None]
        if disk["status"] != "computed" or abs(disk["value"] - CENTER) > CENTER * 1e-12:
            raise AssertionError(disk)
        invoke(0, "render", output, "--out", cases.parent / "position-view")
        data["samples"][0]["covariance_si"][0].append(0.)
        product.write_text(json.dumps(data), encoding="utf-8")
        verify(transfer.replace(pin, digest(product)), 2, "invalid_dimension")
        data = json.loads(original)
        del data["samples"][2]["covariance_si"]
        product.write_text(json.dumps(data), encoding="utf-8")
        verify(transfer.replace(pin, digest(product)), 0, None)
        output = cases.parent / "interior-gap"
        invoke(4, "run", target, "--out", output)
        rows = [json.loads(line) for line in (output / "results.jsonl").read_text().splitlines()]
        duties = [r for r in rows if r["required"]]
        if (len(duties) != 4 or
                sum(r["secondary"] == "C" and r["status"] == "missing_covariance" and
                    r["missing"] == 2 and r["value"] is None for r in duties) != 2 or
                sum(r["secondary"] == "B" and r["status"] == "computed" and
                    r["missing"] == 0 and r["value"] is not None for r in duties) != 2):
            raise AssertionError(duties)
    finally:
        product.write_bytes(original)
    verify(plane + "\n---\n{}\n", 2, "multiple_documents")
    verify(transfer, 0, None)
