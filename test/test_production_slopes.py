"""Checks for the offline production derivative audit."""
from pathlib import Path
import csv
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from production_slopes import worst


class Slopes(unittest.TestCase):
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
