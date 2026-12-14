"""Checks for the offline production derivative audit."""
from pathlib import Path
import csv
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from production_slopes import worst
from derivative_probes import checked, flagged, FRONT


class Slopes(unittest.TestCase):
    def test_limiter_separation(self):
        path = Path(__file__).resolve().parents[1]/"docs/verification/production-slopes/branches"
        with (path/"cloud.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),24)
        for phase in (0.,1.5707963267948966):
            for eq in (6,9,13):
                probe = {r["metric"]:r for r in rows if float(r["phase"])==phase and int(r["eq"])==eq}
                self.assertGreater(float(probe["raw"]["best"]),1e-6)
                active,other = ("work","bezier") if eq==6 else ("bezier","work")
                self.assertGreater(float(probe[other]["best"]),1e-6)
                for method in (active,"both"):
                    self.assertLess(float(probe[method]["best"]),1.e-6)
                    self.assertLess(float(probe[method]["pair"]),1.e-5)

    def test_front_reduction(self):
        row = {h:{"metric":1e-5} for h in FRONT}
        row[FRONT[0]]["metric"] = 0.
        self.assertTrue(flagged(row,"metric"))
        row[FRONT[1]]["metric"] = -1.e-7
        self.assertFalse(flagged(row,"metric"))
        with self.assertRaises(ValueError):
            checked(iter([dict(node=1,raw="nan")]),dict(node=1))
        with self.assertRaises(ValueError):
            checked(iter([dict(node=1)]),dict(node=2))

    def test_recorded_directions_and_components(self):
        table = Path(__file__).resolve().parents[1]/"docs/verification/production-slopes/summary.csv"
        with table.open() as stream:
            records = list(csv.DictReader(stream))
        self.assertEqual(len(records),28)
        for row in records:
            self.assertEqual(int(row["nodes"]),101)
            self.assertLessEqual(float(row["best"]),float(row["pair"]))
        for phase in ("0.0","1.5707963267948966"):
            best = {(int(r["eq"]),r["metric"]):float(r["best"]) for r in records if r["phase"]==phase}
            self.assertEqual(len(best),14)
            # The original 1e-6 row test distinguishes the angular
            # target contribution from the choice of face energy.
            self.assertGreater(best[6,"raw"],1e-6)
            self.assertLess(best[6,"smooth_face"],1e-6)
            for eq in (9,13):
                self.assertGreater(best[eq,"smooth_face"],1e-6)
                self.assertLess(best[eq,"rest"],1e-6)

    def test_worst_node_can_differ_for_adjacent_spacings(self):
        ladder = [1.,.1,.01]
        rows = {i:{h:{"raw":v} for h,v in zip(ladder,values,strict=True)}
                for i,values in ((2,(3.,-2.,4.)), (3,(1.,-5.,1.)))}
        self.assertEqual(worst(rows,"raw",ladder),
                         dict(metric="raw",best=2.,best_node=2,pair=5.,pair_node=3))
        rows[3][.1]["raw"] = float("nan")
        with self.assertRaisesRegex(ValueError,"Nonfinite"):
            worst(rows,"raw",ladder)


if __name__ == "__main__":
    unittest.main()
