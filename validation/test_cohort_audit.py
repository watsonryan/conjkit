## @file test_cohort_audit.py
# @brief Check independent Monte Carlo diagnostics against exhaustive small tables and recorded counts.
# @author Watson
"""No driver, checkpoints, external data or new random draws are needed."""
from decimal import Decimal
from fractions import Fraction
import json
import math
import unittest

if __package__:
    from . import cohort_audit as audit
else:
    import cohort_audit as audit


## @brief Make a small partial study with one completed comparison from the published ledger.
# @return In-memory summary with one failed case and the other cases unscored.
def partial():
    planned = {str(i): 4000 for i in range(2, 55)}
    planned["45"] = 13355592655
    record = dict(
        actual=dict(counts=[2205, planned["45"]],
                    central=[1.5177169199647376e-7, 1.792106259322518e-7],
                    meets_target=True, p_value=0.031649152474422584),
        reference=dict(counts=[599, 4000000000],
                       sample=[1.4975e-7, 1.3799607212919178e-7, 1.6223742375083126e-7]),
        passed=dict(contains=False, overlap=True, precision=True, proportions=True))
    return dict(planned=planned, trials=sum(planned.values()), confidence=.9999, target=.1,
                completed={"45": record}, passed=False, deferred={}, errors={})


## @brief Exercise the independent statistical calculations and fail-closed input checks.
class CohortAudit(unittest.TestCase):
    ## @brief Compare both inclusive tails with rational sums, including zero and all hits.
    def test_binomial(self):
        for n in range(1, 11):
            for p in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(1)):
                terms = [math.comb(n, i)*p**i*(1-p)**(n-i) for i in range(n+1)]
                for x in range(n+1):
                    tails = audit.binomial(x, n, Decimal(float(p)))
                    self.assertEqual(tuple(map(float, tails)), (float(sum(terms[:x+1])),
                                                              float(sum(terms[x:]))))

    ## @brief Verify exact probability ordering with integer combinations, including tied masses.
    def test_fisher(self):
        for n in range(1, 10):
            for m in range(1, 10):
                for x in range(n+1):
                    for y in range(m+1):
                        k = x+y
                        mass = math.comb(n, x)*math.comb(m, y)
                        weights = [math.comb(n, i)*math.comb(m, k-i)
                                   for i in range(max(0, k-m), min(n, k)+1)]
                        expected = Fraction(sum(w for w in weights if w <= mass),
                                            math.comb(n+m, k))
                        self.assertEqual(audit.fisher(x, n, y, m), expected)

    ## @brief Retain the failed containment and all missing rows even when a diagnostic is large.
    def test_row45(self):
        result = audit.audit(json.dumps(partial()).encode())
        self.assertFalse(result["passed"])
        self.assertEqual(result["failed"], [45])
        self.assertEqual(result["passed_count"], 0)
        self.assertEqual(result["unscored"], [r for r in range(2, 55) if r != 45])
        self.assertEqual(result["endpoint_mismatches"], [])
        row = result["rows"][0]
        self.assertEqual(row["checks"], partial()["completed"]["45"]["passed"])
        self.assertEqual(row["conditional_p"], .035034846232941695)
        self.assertEqual(row["conditional_bonferroni_53"], 1)
        self.assertAlmostEqual(row["fixed_upper_tail"], 3.371529054887305e-6, places=20)

    ## @brief A single step toward the observation breaks the outward endpoint bracket.
    def test_moved_limit(self):
        doc = partial()
        limits = doc["completed"]["45"]["actual"]["central"]
        limits[0] = math.nextafter(limits[0], limits[1])
        result = audit.audit(json.dumps(doc).encode())
        self.assertEqual(result["endpoint_mismatches"], [[45, "lower"]])
        self.assertEqual(result["failed"], [45])

    ## @brief Confirm that the audit can pass all 53 comparisons on a complete symmetric fixture.
    def test_complete(self):
        doc = partial()
        doc["planned"]["45"] = 4000
        doc["trials"] = 53*4000
        record = dict(
            actual=dict(counts=[2000, 4000], central=[.46914848958910621, .53085151041089385],
                        meets_target=True, p_value=1.0),
            reference=dict(counts=[1, 2], sample=[.5, .01, .99]),
            passed=dict(contains=True, overlap=True, precision=True, proportions=True))
        doc.update(passed=True, completed={k: record for k in doc["planned"]})
        result = audit.audit(json.dumps(doc).encode())
        self.assertTrue(result["passed"])
        self.assertEqual(result["scope"], "arithmetic_only")
        self.assertIsNone(result["study_passed"])
        self.assertFalse(result["verified_complete"])
        self.assertEqual(result["passed_count"], 53)
        self.assertFalse(result["failed"] or result["unscored"] or result["endpoint_mismatches"])

    ## @brief Reject missing planned cases, changed decisions, invalid counts and duplicate keys.
    def test_damaged(self):
        for change in (
                lambda doc: doc.update(passed=True),
                lambda doc: doc.update(confidence=.99),
                lambda doc: doc.update(target=.2),
                lambda doc: doc["planned"].pop("42"),
                lambda doc: doc["completed"]["45"]["passed"].update(contains=True),
                lambda doc: doc["completed"]["45"]["actual"].update(p_value=True),
                lambda doc: doc["completed"]["45"]["actual"].update(counts=[2205, 10000]),
                lambda doc: doc["completed"]["45"]["actual"].update(counts=[True, 13355592655]),
                lambda doc: doc["completed"]["45"]["reference"].update(counts=[600, 4000000000])):
            doc = partial()
            change(doc)
            with self.assertRaises(ValueError):
                audit.audit(json.dumps(doc).encode())
        raw = json.dumps(partial()).replace('"45": 13355592655', '"45": 1, "45": 13355592655')
        with self.assertRaises(ValueError):
            audit.audit(raw.encode())
