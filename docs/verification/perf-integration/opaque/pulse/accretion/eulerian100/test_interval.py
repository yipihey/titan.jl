import unittest
from pathlib import Path

from compare import rows

ROOT = Path(__file__).parent


class IntervalTests(unittest.TestCase):
    def test_clock_brackets(self):
        profiles = {(r["run"], r["step"]): r for r in rows(ROOT/"interval/profiles.csv")}
        for b in rows(ROOT/"interval/brackets.csv"):
            a = profiles["split", b["left_step"]]
            c = profiles["split", b["right_step"]]
            ref = profiles["thermal", b["step"]]
            self.assertEqual(int(a["step"])+1, int(c["step"]))
            self.assertLess(float(a["elapsed_s"]), float(ref["elapsed_s"]))
            self.assertLessEqual(float(ref["elapsed_s"]), float(c["elapsed_s"]))
            for sample, key in [(a,"left"), (c,"right"), (ref,"reference")]:
                self.assertEqual(sample[b["field"]], b[key])

    def test_crossing_bounds(self):
        for r in rows(ROOT/"interval/delays.csv"):
            for lo, x, hi in [("before_s","arrival_s","after_s"),
                              ("lag_min_s","lag_s","lag_max_s")]:
                self.assertLessEqual(float(r[lo]), float(r[x]))
                self.assertLessEqual(float(r[x]), float(r[hi]))

    def test_cost_ratios(self):
        for name in ("collapse_cost.csv","comparison.csv"):
            for r in rows(ROOT/name):
                self.assertEqual(int(r["count"]), int(r["last"])-int(r["first"])+1)
                ratio = float(r["mean_dt_s"])/float(r["mean_wall_s"])
                self.assertAlmostEqual(ratio/float(r["sim_s_per_wall_s"]), 1., places=6)
