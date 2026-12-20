## @file cli.py
# @brief Exercise installed host commands, strict input handling and transactional failures.
# @author Watson
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_run import check, require
from registry import verify_inventory
from fixtures.build_cases import digest, write_fixture, write_json
from fixtures.check_inputs import exercise_inputs


## @brief Compare native observations to the exact values read by a third-party JSON client.
# @param probe Direct C++ observation program with no JSON writer.
# @param source Original YAML fixture.
# @param path Published run.
def roundtrip(probe, source, path):
    def bits(value):
        return '-' if value is None else struct.unpack('>Q', struct.pack('>d', value))[0]

    manifest = json.loads((path / 'manifest.json').read_text())
    coverage = json.loads((path / 'coverage.json').read_text())
    inventory = json.loads((path / 'inventory.json').read_text())
    observed = [['work', inventory['mandatory'], coverage['incomplete'], manifest['trial_count']]]
    for line in (path / 'results.jsonl').read_text().splitlines():
        r = json.loads(line)
        observed.append(['attempt', r['scenario'] or '-', r['primary'] or '-', r['secondary'] or '-',
                         r['ordinal'], '-' if r['visit'] is None else r['visit'], r['method'], r['revision'],
                         {'expected_inward_entries': 0, 'plane_pc': 1}[r['quantity']],
                         {'computed': 0, 'missing_covariance': 7}[r['status']],
                         r['intervals'], r['missing'], bits(r['value'])])
        for cell in r.get('segments', ()):
            observed.append(['cell', cell['begin_ns'], cell['end_ns'], cell['status_code'], bits(cell['count'])])
    for i,g in enumerate(coverage['geometry']):
        observed.append(['pair', i, g['removed'], g['introduced'], int(g['associated'])])
        for v in g['visits']:
            observed.append(['visit', v['begin_ns'], v['end_ns'], int(v['confirmed']),
                             v['minimum_lo_ns'], v['minimum_hi_ns']])
    expected = subprocess.check_output([probe, source], text=True).splitlines()
    require(expected == [' '.join(map(str,row)) for row in observed], 'native-to-JSON exact rows')


## @brief Refresh file hashes so a rejection exercises the contents of a modified run.
# @param path Private copy of a saved study.
def reseal(path):
    sums = path / 'checksums.json'
    write_json(sums, {name: digest(path / name) for name in json.loads(sums.read_bytes())})


## @brief Rebuild the scientific hash while retaining the resolved binary64 lexemes.
# @param path Private copy of a saved study.
# @param lines Modified rows in output order, including deliberate duplicates.
# @param update_inventory Also forge matching inventory and coverage counts.
def replace_rows(path, lines, *, update_inventory=False):
    (path / 'results.jsonl').write_text('\n'.join(lines) + '\n')
    keys = [json.loads(line)['key'] for line in lines]
    if update_inventory:
        for name in ('inventory.json', 'coverage.json'):
            record = json.loads((path / name).read_bytes())
            record['attempts'] = len(lines)
            if name == 'inventory.json':
                record.update(mandatory=len(lines), keys=keys)
            write_json(path / name, record)
    records = sorted(dict(zip(keys, lines)).items())
    canonical = '{' + ','.join(json.dumps(k) + ':' + v for k, v in records) + '}'
    manifest = path / 'manifest.json'
    raw = manifest.read_text()
    old = json.loads(raw)['scientific_sha256']
    manifest.write_text(raw.replace(old, hashlib.sha256(canonical.encode()).hexdigest()))
    reseal(path)


## @brief Check auxiliary source lifetimes even after the original input tree is removed.
# @param root Private exercise directory.
# @param invoke CLI driver with an expected process status.
def archive_clocks(root, invoke):
    cases = root / 'clock-inputs'
    write_fixture(cases)
    case = cases / 'transfer.yaml'
    body = case.read_text()
    for name, field, epoch in [('catalog.json', 'received_utc', '2024-12-31T23:59:58Z'),
                               ('burn_A.modeled.json', 'expires_utc', '2025-01-01T00:00:05Z')]:
        path = cases / 'inputs' / name
        old = digest(path)
        data = json.loads(path.read_text())
        data[field] = epoch
        write_json(path, data)
        body = body.replace(old, digest(path))
    # Save without an original policy and supply one only when reassessing.
    policy = cases / 'policies/research_v1.json'
    case.write_text(''.join(line for line in body.splitlines(True) if 'policies/' not in line))
    saved = root / 'clock-run'
    invoke(0, 'run', case, '--out', saved)
    (cases / 'inputs').rename(cases / 'detached')
    files = ['manifest.json', 'inventory.json', 'coverage.json', 'results.jsonl']
    for name, epoch, code in [
            ('early', '2024-12-31T23:59:57.999999999Z', 3),
            ('receipt', '2024-12-31T23:59:58Z', 0),
            ('current', '2025-01-01T00:00:04.999999999Z', 0),
            ('expired', '2025-01-01T00:00:05Z', 3),
            ('stale', '2025-01-01T00:00:05.000000001Z', 3),
            ('ordinal', '2025-001T00:00:03Z', 2)]:
        dest = root / ('clock-' + name)
        status = invoke(code, 'assess', saved, '--policy', policy, '--as-of', epoch, '--out', dest)
        if code:
            require(not dest.exists(), 'invalid assessment was published')
            if code == 3:
                cause = 'catalog.json' if name == 'early' else 'burn_A.modeled.json'
                require(cause in status.stderr + status.stdout, 'wrong archive failure')
        else:
            require(all(digest(dest / f) == digest(saved / f) for f in files),
                    'reassessment changed frozen campaign')
            invoke(0, 'compare', saved, dest, '--json')

    manifest = json.loads((saved / 'manifest.json').read_text())
    model = manifest['resolved']
    clocks = {c['path']: c for c in model['archive_clocks']}
    require(len(clocks) == len(model['archive_clocks']) == 7 and manifest['policy_sha256'] is None
            and {path: c['source'] for path, c in clocks.items()} == manifest['inputs'],
            'incomplete authenticated input clocks')
    # This fixture's 37-second offset provides exact, independently specified TAI boundaries.
    require(clocks['inputs/catalog.json']['received_ns'] == '1735689635000000000' and
            clocks['inputs/burn_A.modeled.json']['expires_ns'] == '1735689642000000000',
            'incorrect receipt or exclusive expiry')

    for change in ('before-receipt', 'at-expiry', 'missing-pin', 'extra-pin', 'substitute-pin',
                   'missing-clock', 'repeat-clock', 'role', 'product', 'offset-expiry',
                   'creation', 'missing-roster'):
        path = root / ('resealed-' + change)
        shutil.copytree(saved, path)
        document = 'assessment.json' if change in ('before-receipt', 'at-expiry') else 'manifest.json'
        record = json.loads((path / document).read_text())
        if document == 'assessment.json':
            # Only the assessment changes. The configuration and all scientific digests remain valid.
            record['as_of_ns'] = ('1735689634999999999' if change == 'before-receipt'
                                  else '1735689642000000000')
        else:
            model = record['resolved']
            rows = model['archive_clocks']
            roles = {row['kind']: row for row in rows}
            if change == 'missing-pin':
                del record['inputs']['inputs/catalog.json']
            elif change == 'extra-pin':
                record['inputs']['inputs/unexpected.json'] = 'a' * 64
            elif change == 'substitute-pin':
                record['inputs']['inputs/offsets.json'] = 'a' * 64
            elif change == 'missing-clock':
                rows.remove(roles['maneuver'])
            elif change == 'repeat-clock':
                rows.append(roles['catalog'])
            elif change == 'role':
                roles['catalog']['kind'], roles['offsets']['kind'] = 'offsets', 'catalog'
            elif change == 'product':
                roles['product']['expires_ns'] = '1735689696999999999'
            elif change == 'offset-expiry':
                roles['offsets']['expires_ns'] = model['cutoff_ns']
            elif change == 'creation':
                roles['maneuver']['created_ns'] = model['cutoff_ns']
            else:
                del model['archive_clocks']
        write_json(path / document, record)
        reseal(path)
        result = invoke(3, 'render', path, '--out', 'invalid-clock')
        require('archive' in result.stderr + result.stdout and not (root / 'invalid-clock').exists(),
                'the specific archive defect must stop rendering')


## @brief Require an independently pinned command, measurement, effective arc and complete roster.
# @param root Private test directory.
# @param invoke CLI driver with expected exit codes.
def exercise_executions(root, invoke):
    cases = root / "execution-inputs"
    write_fixture(cases)
    for case in ("post", "replay", "stress"):
        dest = root / case
        invoke(0, "run", cases / (case + ".yaml"), "--out", dest)
        data = json.loads((dest / "manifest.json").read_text())["resolved"]
        rows = [json.loads(line) for line in (dest / "results.jsonl").read_text().splitlines()]
        name = "miss" if case == "stress" else "flown"
        require(len(data["duties"]) == 6 and len(rows) == 11, "missing scenario work")
        for secondary, visits in (("B", 2), ("C", 0)):
            selected = [r for r in rows if r["secondary"] == secondary and r["scenario"] == name]
            coast = [r for r in rows if r["secondary"] == secondary and r["scenario"] == "coast"]
            require(len(selected) == 1 + visits and
                    [r["value"] for r in selected] == [r["value"] for r in coast],
                    "supplied trajectory altered or unflown changes inherited")
        require(all(p["marginalized"] == ["position"] and p["perturbed"] == [] and
                    p["position_error_m"] == p["derivative_error_m"] == 0
                    for p in data["products"]), "residual ownership and geometry error")
        require(data["roster_source"] == digest(cases / f"inputs/{name}.roster.json"), "lost roster")
        if case != "stress":
            link = data["scenarios"][-1]["execution"]
            require(link["command_id"] == "9007199254740993" and
                    link["plan"] == data["scenarios"][1]["history"] and
                    link["measurement"] == digest(cases / "inputs/A.measured.json"),
                    "lost execution record")
        invoke(0, "compare", dest, dest, "--json")
    body = (cases / "post.yaml").read_text()
    bad = cases / "bad.yaml"
    for filename, edit, expected in [
            ("A.measured.json", lambda x: x.update(command_id=3), "command_mismatch"),
            ("A.measured.json", lambda x: x.update(object="B"), "command_mismatch"),
            ("A.measured.json", lambda x: x.update(received_utc="2024-12-31T23:59:59.000000001Z"), "invalid_clock"),
            ("flown.history.json", lambda x: x.update(plan_sha256="a"*64), "command_mismatch"),
            ("flown.roster.json", lambda x: x["cases"].pop(), "inconsistent_inventory")]:
        path = cases / "inputs" / filename
        original, before = path.read_bytes(), digest(path)
        record = json.loads(original)
        edit(record)
        write_json(path, record)
        bad.write_text(body.replace(before, digest(path)))
        error = invoke(2, "validate", bad, "--json")
        require(expected in error.stderr + error.stdout, (expected, error.stderr, error.stdout))
        path.write_bytes(original)
    bad.write_text(body.replace("post_execution", "pre_execution"))
    error = invoke(2, "validate", bad, "--json")
    require("invalid_lineage" in error.stderr + error.stdout, "planning accepted execution")


## @brief Bind a local result to its actual minimum, independently of visit numbering.
# @param root Test directory with a complete transfer study.
# @param invoke CLI driver with expected exit codes.
def exercise_scope(root, invoke):
    original = root / "transfer"
    modified = root / "moved-minimum"
    shutil.copytree(original, modified)
    coverage = json.loads((modified / "coverage.json").read_text())
    first = coverage["geometry"][0]["visits"][0]
    first["minimum_lo_ns"] = str(int(first["minimum_lo_ns"]) - 1)
    write_json(modified / "coverage.json", coverage)
    reseal(modified)
    failed = invoke(3, "compare", original, modified, "--json")
    require("visit scope" in failed.stderr + failed.stdout, "substituted minimum not identified")
    cases = root / "relocated"
    write_fixture(cases)
    spec = cases / "transfer.yaml"
    previous = cases / "inputs/burn_A.modeled.json"
    previous.rename(cases / "inputs/renamed.json")
    spec.write_text(spec.read_text().replace(previous.name, "renamed.json"))
    dest = root / "renamed"
    invoke(0, "run", spec, "--out", dest)
    a, b = [json.loads((d / "manifest.json").read_text()) for d in (original, dest)]
    require(a["scientific_sha256"] == b["scientific_sha256"] and
            a["configuration_sha256"] == b["configuration_sha256"] and
            a["yaml_sha256"] != b["yaml_sha256"], "paths changed scientific identity")


## @brief A variance floor can change the physical model enough to cross the review cut.
# @param root Fixture directory with the standard two-pass case.
# @param invoke CLI driver with expected exit codes.
def exercise_floor(root, invoke):
    original = root / "cases/transfer.yaml"
    case = original.with_name("floored.yaml")
    request = """  - id: conjkit.pc.elrod
    domain: qualified_local_minima
    quantity: plane_pc
    required: true
    options: {minimum_variance_m2: 100000.0}
"""
    case.write_text(original.read_text().replace("policy: ", request + "policy: "))
    dest = root / "floored"
    invoke(0, "run", case, "--out", dest)
    estimates = [json.loads(line) for line in (dest / "results.jsonl").read_text().splitlines()]
    audits = [r["covariance"] for r in estimates if r["method"] == "conjkit.pc.elrod"
              and r["value"] is not None]
    require(len(audits) == 3 and all(a["explicit_floor"] and a["remediated"]
                                    and a["adjusted_variances_m2"] == [100000., 100000.]
                                    and a["original_variances_m2"] == [1., 1.] for a in audits),
            "saved results lost the original or conditioned covariance")
    decisions = json.loads((dest / "assessment.json").read_text())["comparisons"]
    points = [d for d in decisions if d["cut"] == 1e-4 and d["point_at_or_above"] is not None]
    require(sorted(d["point_at_or_above"] for d in points) == [False]*3 + [True]*3,
            "three visits must straddle the cut under different variance floors")
    require(all(not d["disagreement"] for d in points), "mixed variance floors in one comparison")
    invoke(0, "render", dest, "--out", root / "floored-report")


## @brief Run the orbital method on synchronized trajectories with no declared interpolator.
# @param root Fixture directory containing the synthetic campaign.
# @param invoke CLI driver that checks exit status.
def exercise_orbital(root, invoke):
    cases = root / "orbital-cases"
    write_fixture(cases)
    case = cases / "transfer.yaml"
    text = case.read_text().replace("transport: sampled", "transport: cara").replace(
        "orbital: false", "orbital: true").replace("max_step_s: 1.0e-5", "max_step_s: 0.0005")
    # Budget for the nominal rate and four endpoint combinations at every time node.
    text = text.replace("max_nodes: 20000000", "max_nodes: 160000000")
    for name in ("A", "A_prime", "B", "C"):
        product = cases / "inputs" / (name + ".product.json")
        data = json.loads(product.read_text())
        before = digest(product)
        del data["degree"], data["interpolation"]
        if name == "B":
            # Replace the hyperbolic polynomial stress case with an elliptic crossing.
            for i, row in enumerate(data["samples"]):
                row["position_m"][0] = 7000000. + 2.*(i - 2)
                row["velocity_m_s"][0] = 2000.
        write_json(product, data)
        text = text.replace(before, digest(product))
    case.write_text(text)
    dest = root / "orbital"
    invoke(0, "run", case, "--out", dest)
    rows = [json.loads(line) for line in (dest / "results.jsonl").read_text().splitlines()]
    counts = [r for r in rows if r["quantity"] == "expected_inward_entries"]
    require(len(counts) == 4 and all(r["value"] is not None and r["covariance"]["policy"] == "cara"
                                    and int(r["covariance"]["position_evaluations"]) > 0
                                    for r in counts), "missing orbital evidence")
    entries = {(r["scenario"], r["secondary"]): r["value"] for r in counts}
    require(0.39 < entries["coast", "B"] < entries["burn_A", "C"] < 0.40 and
            0. <= entries["coast", "C"] < 1e-18 and 0. <= entries["burn_A", "B"] < 1e-18,
            "orbital count failed to distinguish the direct crossings from the 10 m misses")


## @brief Matching entry counts cannot certify missing screening geometry.
# @param cases Directory containing the transfer fixture and independent count reference.
# @param invoke CLI driver that checks exit status.
def verify_coverage(cases, invoke):
    limited = cases / 'limited.yaml'
    source = (cases / 'transfer.yaml').read_text()
    limited.write_text(source.replace('max_nodes: 8191', 'max_nodes: 1'))
    invoke(4, 'run', limited, '--out', 'limited')
    reference = cases / 'transfer.reference.json'
    result = json.loads(invoke(4, 'verify', 'limited', '--reference', reference, '--json').stdout)
    require(not result['passed'] and not result['coverage_complete'] and
            result['values_passed'] and not result['failures'], 'unresolved geometry passed verification')


## @brief Exercise the process boundary from a working directory outside the case tree.
# @param root New private scratch directory.
# @param cli Absolute executable path.
# @param probe Optional independent native consumer.
def exercise(root, cli, probe):
    cases = root / 'cases'
    write_fixture(cases)

    def invoke(code, *args, cwd=root, env=None):
        result = subprocess.run([cli, *args], cwd=cwd, capture_output=True, text=True, env=env)
        if result.returncode != code:
            raise AssertionError((args, code, result.returncode, result.stdout, result.stderr))
        return result

    def report_subcase(name):
        print(json.dumps({"id": "cli." + name, "failures": 0}))

    exercise_inputs(cases, invoke)
    report_subcase("input")
    exercise_executions(root, invoke)
    verify_inventory(invoke)
    for case in ('plane', 'transfer', 'partial'):
        source = cases / (case + '.yaml')
        manifest = json.loads(invoke(0, 'validate', source, '--json').stdout)
        require(manifest['estimator_calls'] == 0, 'dry run')
        invoke(4 if case == 'partial' else 0, 'run', source, '--out', case)
        check(case, root / case)
        streamed = root / (case + '-stream')
        invoke(4 if case == 'partial' else 0, 'run', source, '--out', streamed, '--stream')
        require({p.name: p.read_bytes() for p in streamed.iterdir()} ==
                {p.name: p.read_bytes() for p in (root / case).iterdir()},
                f'{case} changed when streamed')
        if probe:
            roundtrip(probe, source, root / case)
        if case != 'partial':
            invoke(0, 'verify', case, '--reference', cases / (case + '.reference.json'), '--json')
    report_subcase("partial")
    exercise_scope(root, invoke)
    exercise_floor(root, invoke)
    exercise_orbital(root, invoke)
    plane = (cases / 'plane.yaml').read_text()
    invoke(3, 'verify', 'plane', '--reference', 'absent.json', '--json')
    for field, bad in [('method','conjkit.pc.principal_square'), ('revision','wrong')]:
        mislabeled = json.loads((cases / 'plane.reference.json').read_text())
        mislabeled['rows'][0][field] = bad
        write_json(root / 'shape.json', mislabeled)
        invoke(3, 'verify', 'plane', '--reference', 'shape.json', '--json')
    verify_coverage(cases, invoke)
    partial = json.loads(invoke(5, 'verify', 'partial', '--reference',
                                cases / 'transfer.reference.json', '--json').stdout)
    require(not partial['passed'] and not partial['coverage_complete'] and
            not partial['values_passed'] and partial['failures'], 'missing quantities were unreported')
    reference = json.loads((cases / 'transfer.reference.json').read_text())
    reference['rows'][0]['expected'] += .01
    (root / 'wrong.json').write_text(json.dumps(reference))
    failure = json.loads(invoke(5, 'verify', 'transfer', '--reference', 'wrong.json', '--json').stdout)
    require(not failure['passed'] and failure['coverage_complete'] and not failure['values_passed'],
            'numeric mismatch misreported as missing coverage')
    miss, = failure['failures']
    require(miss['case'] == ['coast', 'A', 'B', 0, None, 'expected_inward_entries']
            and miss['tolerance'] == 1e-6 and miss['expected'] == reference['rows'][0]['expected']
            and abs(miss['observed'] - miss['expected']) > .00999, 'exact failed comparison')
    report_subcase("verify")
    invoke(6, 'run', cases / 'plane.yaml', '--out', 'plane')
    check('plane', root / 'plane')
    invoke(6, 'run', cases / 'plane.yaml', '--out', 'broken',
           env=dict(os.environ, CONJKIT_TEST_WRITE_FAILURE='1'))
    require(not (root / 'broken').exists(), 'partial publish')
    invoke(6, 'run', cases / 'plane.yaml', '--out', 'aborted', '--stream',
           env=dict(os.environ, CONJKIT_TEST_WRITE_FAILURE='1'))
    require(not (root / 'aborted').exists() and not list(root.glob('.aborted.partial-*')),
            'aborted stream left an output or staging directory')
    report_subcase("output")
    (cases / 'comment.yaml').write_text('# independent copy\n' + plane)
    invoke(0, 'run', 'comment.yaml', '--out', root / 'again', cwd=cases)
    delta = json.loads(invoke(0, 'compare', 'plane', 'again', '--json').stdout)
    require(delta['changed'] == 0, 'repeat')
    original = json.loads((root / 'plane/manifest.json').read_text())
    replay = json.loads((root / 'again/manifest.json').read_text())
    require(original['yaml_sha256'] != replay['yaml_sha256'] and
            original['scientific_sha256'] == replay['scientific_sha256'], 'raw and scientific hashes')
    other = plane.replace('id: conjkit.pc.disk, required: true','required: true, id: conjkit.pc.disk')
    (cases / 'permuted.yaml').write_text(other)
    invoke(0, 'run', cases / 'permuted.yaml', '--out', 'permuted')
    require((root / 'permuted/results.jsonl').read_bytes() ==
            (root / 'plane/results.jsonl').read_bytes(), 'mapping order')
    (cases / 'ordered.yaml').write_text(plane.replace('conjkit.pc.disk', 'swap')
                                     .replace('conjkit.pc.elrod', 'conjkit.pc.disk')
                                     .replace('swap', 'conjkit.pc.elrod'))
    invoke(0, 'run', cases / 'ordered.yaml', '--out', 'ordered')
    order = [json.loads(line) for line in (root / 'ordered/results.jsonl').read_text().splitlines()]
    require([(r['ordinal'], r['method']) for r in order[:2]] ==
            [(0,'conjkit.pc.elrod'), (1,'conjkit.pc.disk')], 'request order')
    (cases / 'optional.yaml').write_text(plane + '  - {id: Pc2D_Hall, required: false}\n')
    invoke(0, 'run', cases / 'optional.yaml', '--out', 'optional')
    optional = json.loads((root / 'optional/results.jsonl').read_text().splitlines()[-1])
    require(optional['value'] is None and optional['status'] == 'reference_only', 'optional denial')
    invoke(0, 'verify', 'optional', '--reference', cases / 'plane.reference.json', '--json')
    if probe:
        report_subcase("roundtrip")
    archive_clocks(root, invoke)
    alt = cases / 'inputs/A_prime.product.json'
    old = digest(alt)
    content = json.loads(alt.read_text())
    content['revision'] += 1
    write_json(alt, content)
    (cases / 'changed.yaml').write_text((cases / 'transfer.yaml').read_text().replace(old, digest(alt)))
    invoke(0, 'run', cases / 'changed.yaml', '--out', 'changed')
    diff = json.loads(invoke(0, 'compare', 'transfer', 'changed', '--json').stdout)
    require(diff['changed_inputs'] == ['inputs/A_prime.product.json'] and
            any('primary_revision' in entry['fields'] and entry['suppressed']
                for entry in diff['differences']), 'source substitution')
    report_subcase("compare")
    invoke(0, 'render', 'transfer', '--out', 'view')
    require((root / 'view/index.html').is_file(), 'offline HTML')
    invoke(0, 'assess', 'transfer', '--policy', cases / 'policies/research_v1.json',
           '--as-of', '2025-01-01T00:00:00Z', '--out', 'review')
    for bad in ['2024-12-31T23:59:54Z', '2025-01-01T00:01:00Z']:
        invoke(3, 'assess', 'transfer', '--policy', cases / 'policies/research_v1.json',
               '--as-of', bad, '--out', 'invalid-time')
    require((root / 'review/results.jsonl').read_bytes() ==
            (root / 'transfer/results.jsonl').read_bytes(), 'reassessment modified science')
    altered = json.loads((cases / 'policies/research_v1.json').read_text())
    altered['cuts'] = [1.e-4, .5]
    write_json(root / 'custom.json', altered)
    invoke(0, 'assess', 'transfer', '--policy', 'custom.json', '--as-of',
           '2025-01-01T00:00:00Z', '--out', 'review2')
    policy = json.loads(invoke(0, 'compare', 'transfer', 'review2', '--json').stdout)
    require(policy.get('policy_changed') and policy['changed'] == 0
            and len(policy['cut_changes']) == 28, 'policy and scientific differences')
    for change in ('clearance', 'cut', 'erase'):
        path = root / change
        shutil.copytree(root / 'transfer', path)
        record = json.loads((path / 'assessment.json').read_text())
        if change == 'clearance':
            record['clearance'] = True
        elif change == 'cut':
            record['comparisons'][0]['planning'] = 'no'
        else:
            record['comparisons'].pop()
        write_json(path / 'assessment.json', record)
        reseal(path)
        invoke(3, 'render', path, '--out', 'invalid')
    for change in ("mixed-support", "support-gap", "invalid-support", "no-witness"):
        path = root / change
        shutil.copytree(root / "transfer", path)
        coverage = json.loads((path / "coverage.json").read_text())
        visits = [v for g in coverage["geometry"] for v in g["visits"]]
        require(len(visits) == 3, "transfer visit count")
        v = visits[0]
        require(int(v["begin_ns"]) <= int(v["inside_lo_ns"]) <= int(v["inside_hi_ns"]) <=
                int(v["end_ns"]), "inward contact interval")
        if change == "mixed-support":
            del v["inside_lo_ns"], v["inside_hi_ns"]
        elif change == "support-gap":
            del v["inside_lo_ns"]
        elif change == "invalid-support":
            v["inside_hi_ns"] = str(int(v["end_ns"]) + 1)
        else:
            v.update(confirmed=False, inside_lo_ns=None, inside_hi_ns=None)
        write_json(path / "coverage.json", coverage)
        reseal(path)
        invoke(3, "render", path, "--out", change + "-report")
    for change in ('begin', 'count', 'evidence', 'unsupported', 'claim'):
        path = root / change
        shutil.copytree(root / 'transfer', path)
        lines = (path / 'results.jsonl').read_text().splitlines()
        row = json.loads(lines[0])
        if change == 'begin':
            row['segments'][2]['begin_ns'] = row['segments'][0]['begin_ns']
        elif change == 'count':
            row['segments'][0]['count'] += .01
        elif change == 'evidence':
            row['evidence'] = 'independent_bound'
        elif change == 'unsupported':
            row['segments'][0]['status_code'] = 6
        else:
            coverage = json.loads((path / 'coverage.json').read_text())
            coverage['geometry'][2]['removed'] += 1
            write_json(path / 'coverage.json', coverage)
        lines[0] = json.dumps(row, separators=(',', ':'))
        replace_rows(path, lines)
        invoke(3, 'render', path, '--out', 'bad-report')
    for change in ('drop', 'repeat', 'substitute', 'byte', 'unknown-status', 'alter-domain'):
        path = root / change
        shutil.copytree(root / 'plane', path)
        lines = (path / 'results.jsonl').read_text().splitlines()
        if change == 'drop':
            lines.pop()
        elif change == 'repeat':
            lines.append(lines[0])
        elif change == 'unknown-status':
            lines[1] = lines[1].replace('"status":"computed"', '"status":"unsupported"')
        elif change == 'alter-domain':
            lines[1] = lines[1].replace('"domain":"encounter_plane"', '"domain":"full_window"')
        else:
            lines[1] = lines[0]
        if change == 'byte':
            (path / 'results.jsonl').write_text('\n'.join(lines) + '\n')
        else:
            replace_rows(path, lines, update_inventory=True)
        invoke(3, 'verify', path, '--reference', cases / 'plane.reference.json', '--json')
    write_fixture(cases)
    with (cases / 'inputs/C.product.json').open('ab') as handle:
        handle.write(b' ')
    report_subcase("failure")
    frozen = invoke(3, 'validate', cases / 'transfer.yaml', '--json')
    require('digest_mismatch inputs/C.product.json' in frozen.stdout + frozen.stderr,
            'identify the exact changed product')
    report_subcase('frozen')


if __name__ == '__main__':
    with TemporaryDirectory() as directory:
        exercise(Path(directory), Path(sys.argv[1]).resolve(),
                 Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None)
    print('All CLI statuses and saved-run checks passed.')
