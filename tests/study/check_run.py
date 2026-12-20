## @file check_run.py
# @brief Check immutable study rows against analytic Gaussian masses and exact encounter times.
# @author Watson
"""Read-only validation without a Conjkit library or executable."""
import argparse
import hashlib
import json
import math
from pathlib import Path


## @brief Reject a false assertion even under Python optimization.
# @param ok Invariant under test.
# @param message Name of the failed obligation.
def require(ok, message):
    if not ok:
        raise ValueError(message)


## @brief Verify every published payload and independently derive expected science rows.
# @param case Name of a synthetic ground study.
# @param run Directory with a checksummed record.
def check(case: str, run: Path):
    def read(name):
        return json.loads((run / name).read_bytes())

    sums = read('checksums.json')
    names = {'manifest.json', 'inventory.json', 'results.jsonl', 'coverage.json', 'assessment.json'}
    require(set(sums) == names, 'payload roster')
    for name, digest in sums.items():
        require(hashlib.sha256((run / name).read_bytes()).hexdigest() == digest, name)
    rows = [json.loads(line) for line in (run / 'results.jsonl').read_text().splitlines()]
    inventory = read('inventory.json')
    coverage = read('coverage.json')
    require(len(rows) == len(set(r['key'] for r in rows)), 'duplicate key')
    require(sorted(inventory['keys']) == sorted(r['key'] for r in rows), 'inventory')
    require(coverage['complete'] == (case != 'partial'), 'mandatory status')
    require(not read('assessment.json')['clearance'], 'authority')
    p = -math.expm1(-.5)
    if case == 'plane':
        actual = sorted(rows, key=lambda item: item['ordinal'])
        require([r['method'] for r in actual] ==
                ['conjkit.pc.disk', 'conjkit.pc.elrod', 'conjkit.pc.foster.circle'], 'methods')
        for i, row in enumerate(actual):
            require(row['ordinal'] == i and row['quantity'] == 'plane_pc' and
                    abs(row['value'] - p) <= p * 1e-12, 'analytic plane')
        return
    visits = {('coast', 'B'): [1, 3], ('coast', 'C'): [],
              ('burn_A', 'B'): [], ('burn_A', 'C'): [2]}
    require(len(rows) == 7 and len(coverage['geometry']) == 4, 'study size')
    seen = set()
    expected_keys = set()
    for g in coverage['geometry']:
        pair = g['scenario'], g['secondary']
        require(g['primary'] == 'A' and pair not in seen, 'pair role')
        seen.add(pair)
        expected = visits[pair]
        require(len(g['visits']) == len(expected), 'visit count')
        require(g['introduced'] == int(pair == ('burn_A', 'C')) and
                g['removed'] == 2 * int(pair == ('burn_A', 'B')), 'transfer')
        expected_keys.add((*pair, 0, None))
        for j, (v, ms) in enumerate(zip(g['visits'], expected)):
            t = 1735689637000000000 + ms * 1000000
            require(v['confirmed'] and int(v['minimum_lo_ns']) <= t <= int(v['minimum_hi_ns']),
                    'analytic TCA')
            expected_keys.add((*pair, 1, j))
    require(seen == set(visits), 'missing duty')
    for row in rows:
        pair = row['scenario'], row['secondary']
        expected_keys.remove((*pair, row['ordinal'], row['visit']))
        require(row['primary'] == 'A', 'primary')
        if row['visit'] is not None:
            require(row['quantity'] == 'plane_pc' and row['required'] is False, 'diagnostic scope')
            if row['value'] is not None:
                require(abs(row['value'] - p) <= p * 1e-12, 'local mass')
            continue
        require(row['quantity'] == 'expected_inward_entries' and row['intervals'] == 4 and
                row['required'] and row.get('pc') is None, 'count, not point probability')
        if case == 'partial' and pair[1] == 'C':
            require(row['status'] == 'missing_covariance' and row['value'] is None and
                    row['missing'] > 0, 'missing support')
        else:
            n = len(visits[pair])
            value = row['value']
            require(math.isfinite(value) and value >= 0 and row['missing'] == 0 and
                    (abs(value - n*p) <= 1e-6 if n else value < 1e-12), 'analytic count')
    require(not expected_keys, 'absent rows')


## @brief Check a published run against the named synthetic case.
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--case', choices=['plane', 'transfer', 'partial'], required=True)
    parser.add_argument('--run', type=Path, required=True)
    args = parser.parse_args()
    check(args.case, args.run)
    print(args.case, 'verified')


if __name__ == '__main__':
    main()
