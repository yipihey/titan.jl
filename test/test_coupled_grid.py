import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from compare_coupled_grid import compare

DATA = ROOT/"docs/verification/graded-transfer/cloud209/coupled"


class CoupledGrid(unittest.TestCase):
    def test_saved_interval(self):
        rows = list(compare(DATA))
        self.assertEqual(len(rows),20)
        with (DATA/"comparison.csv").open() as stream:
            self.assertEqual(list(csv.DictReader(stream)),[{k:str(v) for k,v in r.items()} for r in rows])
        with (DATA/"states.csv").open() as stream:
            states = {r["label"]:r for r in csv.DictReader(stream)}
        for r in rows:
            if r["point"]=="endpoint" and r["reference"]=="control":
                state = states[r["label"]]
                self.assertEqual(r["T_max_abs"],float(state["max_K"]))
                self.assertEqual(r["xH2_max_abs"],float(state["max_xH2"]))
        with (DATA/"stages.csv").open() as stream:
            for row in csv.DictReader(stream):
                self.assertLessEqual(max(float(row[k]) for k in ("thermal","relative")),1e-6)
