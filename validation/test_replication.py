## @file test_replication.py
# @brief Verify independent pilot registration, fresh streams, exact joins and simultaneous limits.
# @author Watson
from decimal import Decimal, localcontext
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

if __package__:
    from . import cohort_identity, parity_141560e, replication as pilot
else:
    import cohort_identity
    import parity_141560e
    import replication as pilot


## @brief Check statistical and execution controls without needing the external corpus.
class Replication(unittest.TestCase):
    ## @brief A longer study or edited roster must never run through the pilot interface.
    def test_preregister(self):
        with TemporaryDirectory() as temp:
            driver = Path(temp)/"binary"
            driver.write_bytes(b"test image")
            path = Path(temp)/"plan.json"
            pin = pilot.freeze(driver, path)
            self.assertEqual(pilot.read_plan(driver, path, pin), json.loads(path.read_bytes()))
            with self.assertRaises(FileExistsError):
                pilot.freeze(driver, path)
            with self.assertRaisesRegex(ValueError, "digest"):
                pilot.read_plan(driver, path, "0"*64)
            driver.write_bytes(b"new image")
            with self.assertRaisesRegex(ValueError, "design"):
                pilot.read_plan(driver, path, pin)
            driver.write_bytes(b"test image")
            edited = json.loads(path.read_bytes())
            edited["rows"][0]["shards"][0]["stop"] += 10
            path.write_text(json.dumps(edited))
            with self.assertRaisesRegex(ValueError, "design"):
                pilot.read_plan(driver, path, pilot.compare.digest(path.read_bytes()))

    ## @brief Enforce the exact pilot population, shortened last shard and separation from old streams.
    def test_keys(self):
        plan = pilot.design("a"*64)
        keys = set()
        self.assertEqual([r["row"] for r in plan["rows"]], [3, 41, 42, 45])
        for item in plan["rows"]:
            self.assertEqual([(x["start"], x["stop"]) for x in item["shards"]],
                             [(0, 4096), (4096, 8192), (8192, 8193)])
            keys.update(x["seed"] for x in item["shards"])
        self.assertEqual(len(keys), 12)
        archived = cohort_identity.duties(parity_141560e.roster())
        self.assertTrue(keys.isdisjoint(task[0]["seed"] for task in archived.values()))

    ## @brief Compare tail inversion with exact zero-hit and two-trial analytic limits.
    def test_simultaneous(self):
        with localcontext() as ctx:
            ctx.prec = 70
            alpha = Decimal("0.0001")/8
            for k, l, h in [(0, Decimal(0), 1-alpha.sqrt()),
                            (1, 1-(1-alpha).sqrt(), (1-alpha).sqrt()),
                            (2, alpha.sqrt(), Decimal(1))]:
                lo, hi = pilot.simultaneous(k, 2)
                self.assertLessEqual(Decimal(lo), l)
                self.assertGreaterEqual(Decimal(hi), h)
                self.assertGreater(Decimal(math.nextafter(lo, 1)), l)
                self.assertLess(Decimal(math.nextafter(hi, 0)), h)
        for invalid in ((-1, 4), (4, 3), (0, 0), (0, 8194), (True, 2)):
            with self.assertRaises(ValueError):
                pilot.simultaneous(*invalid)

    ## @brief Boundaries at 95 percent use one tail and a strict comparison.
    def test_zero_hits(self):
        with localcontext() as ctx:
            ctx.prec = 68
            for n in (29_957_321, 29_957_322):
                hi = pilot.zero_upper(n)
                self.assertEqual(hi < 1.e-7, n == 29_957_322)
                self.assertLessEqual((1-Decimal(hi))**n, Decimal(".05"))
                self.assertGreater((1-Decimal(math.nextafter(hi, 0)))**n, Decimal(".05"))

    ## @brief Replay a synthetic positive-control input using three distinct checkpoint histories.
    @unittest.skipUnless(os.getenv("CONJKIT_CANDIDATE"), "requires installed validation worker")
    def test_shards(self):
        driver = Path(os.environ["CONJKIT_CANDIDATE"]).resolve().with_name("conjkit_orbital")
        version = pilot.compare.digest(driver.read_bytes())
        raw = (Path(__file__).resolve().parents[1]/"examples/synthetic.cdm").read_bytes()
        raw = raw.replace(b"TCA =", b"COMMENT HBR = 60 [m]\nTCA =", 1)
        row = dict(pilot.design(version)["rows"][0], message="SYNTHETIC-001",
                   cdm=pilot.compare.digest(raw))
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            with self.assertRaisesRegex(ValueError, "CDM"):
                pilot.rehearse(driver, version, row, raw+b" ", folder)
            actual = pilot.rehearse(driver, version, row, raw, folder)
            self.assertEqual(actual["counts"][1], 8193)
            self.assertGreater(actual["counts"][0], 0)
            self.assertEqual(len(actual["checkpoint_sha256"]), 3)
            self.assertFalse(actual["clearance"])
            self.assertEqual(len(list(folder.glob("*/row-*.json"))), 9)
            with self.assertRaises(FileExistsError):
                pilot.rehearse(driver, version, row, raw, folder)

    ## @brief Reconstruct a zero-hit denominator independently of any producer summary.
    def test_verify_shards(self):
        image = "0"*64
        row = pilot.design(image)["rows"][1]
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            digests = []
            for i, spec in enumerate(row["shards"]):
                count = spec["stop"]-spec["start"]
                identity = dict(driver=image, cdm=row["cdm"], row=41, batch=i, count=count,
                                seed=spec["seed"], confidence=.9999)
                line = (row["message"] + " 10 0 .1 .1 0 .2 0 .2 4 .3 0 .3 5 0 " +
                        str(count) + " 0 .99999 0 -2 3\n")
                shard = dict(identity=identity, output=line, checksum=pilot.cohort.checksum(identity, line))
                path = folder/f"row-41-{i:05d}.json"
                pilot.cohort.save(path, shard)
                digests.append(pilot.compare.digest(path.read_bytes()))
            self.assertEqual(pilot.recount(folder, row, image, digests), ([0, 8193], [-2, 3]))
            with self.assertRaisesRegex(ValueError, "digest"):
                pilot.recount(folder, row, image, digests[::-1])
            identity["seed"] += 1
            shard["checksum"] = pilot.cohort.checksum(identity, line)
            pilot.cohort.save(path, shard)
            digests[-1] = pilot.compare.digest(path.read_bytes())
            with self.assertRaisesRegex(ValueError, "identity"):
                pilot.recount(folder, row, image, digests)

    ## @brief Tampered intervals must fail even when the trial denominator and report agree.
    def test_limits(self):
        p = Decimal(1-(1+.9999)/2)
        with localcontext() as ctx:
            ctx.prec = 85
            exact = 1-p.sqrt()
            upper = float(exact)
            if Decimal(upper) < exact:
                upper = math.nextafter(upper, 1.)
        pilot.check_marginal(0, 2, [0., upper])
        # A separate 100-digit evaluation of 1-(1-(1+.9999)/2)^(1/8193).
        pilot.check_marginal(0, 8193, [0., float.fromhex("0x1.3cae75be77959p-10")])
        with self.assertRaisesRegex(ValueError, "marginal"):
            pilot.check_marginal(0, 8193, [0., float.fromhex("0x1.3cae75be77958p-10")])
        with self.assertRaisesRegex(ValueError, "marginal"):
            pilot.check_marginal(0, 8193, [0., float.fromhex("0x1.3cae75be77957p-10")])
        for wrong in (0., math.nextafter(upper, 0.), math.nextafter(upper, 1.)):
            with self.assertRaisesRegex(ValueError, "marginal"):
                pilot.check_marginal(0, 2, [0., wrong])
