## @file test_parity_141560e.py
# @brief Independently exercise row 52, cohort identity substitution and disjoint trial accounting.
# @author Watson
"""Use offline fixtures and small deterministic control batches only."""
import copy
from decimal import Decimal, localcontext
import hashlib
import json
import unittest

if __package__:
    from . import cohort_identity as identity, parity_141560e as parity
else:
    import cohort_identity as identity
    import parity_141560e as parity


## @brief One archived hard case, with automatic adoption distinct from forced reduction.
# @return Complete numerical inputs needed by the independent row comparator.
def row52():
    return dict(row=52, key="000048901_conj_000048903_20211219_182317_20211217_232706",
                seed=0x434A4B00+52,
                reference=dict(stages=[4.5143732396186825e-81, 1.7979607001859226e-11,
                                       1.3099446898632536e-6], flags=[111, 11, 0],
                               sample=[1.29575e-6, 1.2607114003488771e-6, 1.3315155670196735e-6],
                               counts=[5183, 4_000_000_000]),
                actual=dict(method=35, review=False, adopted=1.3094808167755501e-6,
                            attempted=[True, True, True, False], flags=[111, 11, 0],
                            stages=[4.514373246368302e-81, 1.311923640961434e-6,
                                    1.3094808167755501e-6]),
                passed=dict(plane=False, reduced=False, integrated=True, selected=True),
                decisions=dict(flips=dict(plane=[], reduced=[1e-8, 1e-7, 1e-6],
                                          integrated=[], selected=[])))


## @brief Build synthetic, internally consistent archived worker bytes on a known trial range.
# @param task Authenticated ordinal.
# @param expected Cohort identity for the declared interval.
# @param hits Synthetic observed successes.
# @return Task, bytes, and a separate fixture digest.
def checkpoint(task, expected, hits=2):
    count = expected["count"]
    text = (f"TEST 10 0 0.1 0.1 0 0.1 0 0.1 0 0.1 0 0.1 1 "
            f"{hits} {count} 0 1 0 -1 1\n")
    digest = hashlib.sha256(json.dumps([expected, text], sort_keys=True).encode()).hexdigest()
    raw = json.dumps(dict(identity=expected, output=text, checksum=digest)).encode()
    return task, raw, hashlib.sha256(raw).hexdigest()


## @brief Test frozen analytical and statistical acceptance contracts independently.
class ArchivedExpectations(unittest.TestCase):
    ## @brief Preserve the row 52 failed comparison and all three diagnostic flips.
    def test_forced_reduction(self):
        expected = parity.roster()[52]
        for lane in ("original", "si"):
            rows, changes = parity.compare_row(row52(), expected, lane)
            self.assertEqual(changes, [])
            self.assertEqual(rows[1]["flips"], [1e-8, 1e-7, 1e-6])
            self.assertFalse(rows[1]["within"])
            self.assertEqual(rows[1]["flags"], 11)
            self.assertEqual(rows[3]["selected_code"], 35)
            self.assertEqual(rows[3]["flips"], [])
            self.assertTrue(rows[3]["within"])
        for mutation in (dict(method=25), dict(review=True), dict(flags=[111, 0, 0]),
                         dict(attempted=[True, True, False, False]),
                         dict(adopted=1.311923640961434e-6)):
            row = row52()
            row["actual"].update(mutation)
            with self.subTest(mutation=mutation):
                self.assertTrue(parity.compare_row(row, expected, "si")[1])

    ## @brief Reject each of the three self-consistent replacements demonstrated by the review.
    def test_substitution(self):
        frozen = parity.roster()
        summary = dict(driver=identity.DRIVER, confidence=.9999, target=.1,
                       planned={str(n): int(r["planned"]) for n, r in frozen.items()}, completed={})
        self.assertEqual(identity.bind(summary), frozen)
        for key in ("41", "42", "45"):
            doc = copy.deepcopy(summary)
            doc["planned"][key] = doc["planned"]["2"]
            doc["trials"] = sum(doc["planned"].values())
            with self.subTest(row=key), self.assertRaisesRegex(ValueError, "plan mismatch on row "+key):
                identity.bind(doc)
            doc = copy.deepcopy(summary)
            doc["completed"][key] = dict(reference=row52()["reference"])
            with self.assertRaisesRegex(ValueError, "reference mismatch on row "+key):
                identity.bind(doc)
        summary.update(driver="substituted")
        with self.assertRaisesRegex(ValueError, "driver"):
            identity.bind(summary)

    ## @brief Require disjoint, immutable tasks even if a faulty producer recomputes its checksum.
    def test_checkpoint_inventory(self):
        expected = {2: dict(message="TEST", cdm="1"*64, planned=identity.BATCH+5)}
        plan = identity.duties(expected)
        self.assertEqual([task[1:] for task in plan.values()],
                         [(0, identity.BATCH), (identity.BATCH, identity.BATCH+5)])
        a, b = [checkpoint(key, task[0]) for key, task in plan.items()]
        full = identity.reconcile(expected, [a, b])
        self.assertEqual(full, identity.reconcile(expected, [b, a, b]))
        self.assertTrue(full["rows"][0]["complete"])
        self.assertEqual(full["rows"][0]["hits"], 4)
        partial = identity.reconcile(expected, [a, a])["rows"][0]
        self.assertFalse(partial["complete"])
        self.assertEqual(partial["missing"], [[identity.BATCH, identity.BATCH+5]])
        second = plan[(2, 1)][0]
        first = plan[(2, 0)][0]
        for edit in (dict(seed=first["seed"]), dict(row=3), dict(cdm="2"*64), dict(count=6),
                     dict(driver="different"), dict(batch=0), dict(confidence=.95)):
            with self.subTest(edit=edit), self.assertRaisesRegex(ValueError, "identity mismatch"):
                identity.reconcile(expected, [a, checkpoint((2, 1), dict(second, **edit))])
        with self.assertRaisesRegex(ValueError, "conflicting retry"):
            identity.reconcile(expected, [a, b, checkpoint((2, 1), second, 3)])
        with self.assertRaisesRegex(ValueError, "untrusted checkpoint"):
            identity.reconcile(expected, [a, (b[0], b[1]+b" ", b[2])])
        with self.assertRaisesRegex(ValueError, "unexpected task"):
            identity.reconcile(expected, [((2, 2), *b[1:])])

    ## @brief Separate one-sided 95 percent zero-hit bounds from central intervals.
    def test_zero_hits(self):
        with localcontext() as ctx:
            ctx.prec = 65
            for n in (29_957_321, 29_957_322):
                upper = 1 - (Decimal(".05").ln()/n).exp()
                central = 1 - (Decimal(".025").ln()/n).exp()
                self.assertEqual(upper < Decimal("1e-7"), n == 29_957_322)
                self.assertGreater(upper, 0)
                self.assertGreater(central, upper)
