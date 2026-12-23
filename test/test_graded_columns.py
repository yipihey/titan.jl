from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_column_report import STEPS, read


class ColumnStudy(unittest.TestCase):
    def test_archived_bounds_and_ledger(self):
        rows = read(ROOT/"docs/verification/graded-transfer/profile/columns/screen.csv")
        self.assertEqual(len(rows),3*len(STEPS))
        for step in STEPS:
            block = [r for r in rows if int(r["step"])==step]
            self.assertEqual([float(r["cut"]) for r in block],[1e-6,1e-4,.01])
            for key in ("sha","column","work","net","escaped","absorbed"):
                self.assertEqual(len({r[key] for r in block}),1)
            for key in ("column_bins","population_bins","column_lines","population_lines",
                        "column_error","population_error"):
                values = [float(r[key]) for r in block]
                self.assertEqual(values,sorted(values))
            for r in block:
                self.assertTrue(0<=int(r["column_lines"])<=int(r["population_lines"])<=231)
                self.assertTrue(0<=int(r["column_bins"])<=int(r["population_bins"])<=int(r["work"]))
                self.assertTrue(0<=float(r["column_error"])<=float(r["population_error"]))
                imbalance = float(r["net"])-float(r["escaped"])-float(r["absorbed"])
                self.assertLess(abs(imbalance),1e-12*float(r["absolute_gas"]))
                self.assertLess(float(r["discrepancy"]),1e-12)
        self.assertEqual(rows[1]["population_bins"],rows[1]["work"])
        self.assertLess(float(rows[1]["cmb_error"]),float(rows[1]["spontaneous_error"]))
        self.assertEqual(int(rows[-1]["population_lines"]),0)
