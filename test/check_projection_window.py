"""Validate the projected solver window with the archived search and costs."""
from pathlib import Path
import sys
import unittest

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/"scripts"))
from compare_projection_window import searches, records, summary


class ProjectionTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p = repo/"docs/verification/z19-gravity-time/recovery/projection"
        cls.trials = list(records(p/"search.csv"))
        cls.attempts = list(records(p/"attempts.csv"))
        cls.summary = list(records(p/"summary.csv"))[-1]
        cls.steps = [dict(r,absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"])
                     for r,rad,cost in zip(*(records(p/f"{k}.csv") for k in ("sequence","radiation","cost")),
                                           strict=True) if r["goal"]=="2"]

    def test_searches(self):
        decisions = list(searches(self.trials,173,183))
        self.assertEqual(len(decisions),60)
        self.assertEqual(sum(r["passed"] for r in decisions),10)
        self.assertEqual(self.attempts,[{k:str(v) for k,v in r.items()} for r in decisions])

    def test_missing(self):
        with self.assertRaisesRegex(ValueError,"Incomplete line search"):
            list(searches(self.trials[:5],173,183))

    def test_damping(self):
        for k,v in [("merit","inf"),("alpha","0"),("passed","false"),("step","173")]:
            with self.subTest(key=k),self.assertRaises(ValueError):
                list(searches([self.trials[0]|{k:v}],173,183))

    def test_totals(self):
        row = summary("projected",self.steps)
        self.assertEqual({k:str(v) for k,v in row.items()},self.summary)
        self.assertEqual(row["steps"],10)
        self.assertEqual(row["be"],0)
        self.assertEqual(row["gmres"],11447)

    def test_invalid_budget(self):
        for k in ("dE_tot","absolute_erg","held_erg","wall_s","imbalance"):
            with self.subTest(key=k),self.assertRaises(ValueError):
                summary("invalid",[self.steps[0]|{k:"nan"}])


if __name__=="__main__":
    unittest.main()
