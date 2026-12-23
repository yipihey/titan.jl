"""Conditional sensitivity to the tabulated ground-state charge rates."""
from decimal import Decimal
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_charge import DATA, compare, pairs, tabulated


class ChargeTransfer(unittest.TestCase):
    def test_bracket(self):
        self.assertEqual(tabulated(Decimal(30000), "linear"),
                         [Decimal("1.22e-8"), Decimal("1.23e-8")])
        for t in (24999,35001):
            with self.assertRaises(ValueError):
                tabulated(Decimal(t),"linear")

    def test_charge_redistribution(self):
        count = 0
        for grid in ("coarse","fine"):
            for _, pair in pairs(DATA/grid/"ions.csv"):
                trials = [compare(pair,m) for m in ("linear","log","low_ratio","high_ratio")]
                for linear, log, low, high in zip(*trials):
                    count += 1
                    for row in (linear,log,low,high):
                        self.assertLess(abs(row["delta_charge"]), Decimal("1e-34"))
                        self.assertLess(abs(row["error_H"]), Decimal("1e-60"))
                        self.assertLess(abs(row["error_D"]), Decimal("1e-60"))
                        self.assertLess(row["eval_D"],0)
                        self.assertGreater(row["eval_H"],0)
                    self.assertLess(low["relative_D"],linear["relative_D"])
                    self.assertLess(linear["relative_D"],high["relative_D"])
                    self.assertLess(abs(log["relative_D"]-linear["relative_D"]),Decimal("3e-5"))
                    self.assertTrue(linear["table"] < 1 < linear["fit"])
                    self.assertTrue(linear["trial_H"] < 0 < linear["net_H"])
                    self.assertTrue(-0.019 < float(linear["relative_D"]) < -0.017)
        self.assertEqual(count,42)


if __name__ == "__main__":
    unittest.main()
