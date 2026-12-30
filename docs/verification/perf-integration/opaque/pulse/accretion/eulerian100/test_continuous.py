"""Checks of paired measurements, separate from the Julia radiation tests."""
import unittest
from pathlib import Path

from compare import rows

ROOT=Path(__file__).parent/"matched/continuous"


class MatchingTests(unittest.TestCase):
    def test_measurements(self):
        a,b=[list(rows(ROOT/(label+"_cost.csv"))) for label in ("binary","continuous")]
        self.assertEqual(len(a),3)
        for x,y in zip(a,b,strict=True):
            for key in ("time","time_lo","n","i","dt"):
                self.assertEqual(x[key],y[key])
            for r in (x,y):
                self.assertEqual(int(r["gm_mid"])+int(r["gm_end"]),int(r["gmres"]))
                self.assertLessEqual(float(r["closure"]),1e-6)
                self.assertGreater(float(r["wall_s"]),0)

    def test_angular_state(self):
        pairs=list(rows(ROOT/"angular.csv"))
        self.assertEqual([(int(r["n"]),int(r["i"])) for r in pairs],[(1,1),(1,2),(2,2),(2,3)])
        for r in pairs:
            for field in ("max_angular_l1","base_gap","continuous_gap"):
                self.assertTrue(0<=float(r[field])<1e-6)
