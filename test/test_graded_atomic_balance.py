"""Check conditional H balance, its interpolation and the bidirectional split."""
import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"docs/verification/graded-start/quarter/collapse"
sys.path.insert(0,str(ROOT/"scripts"))
from graded_atomic_balance import compare, matched, read


class AtomicBalance(unittest.TestCase):
    def setUp(self):
        self.rows = read(DATA/"atomic_balance.csv")
        with (DATA/"inner_heat.csv").open() as f:
            self.pins = [r for r in csv.DictReader(f) if r["match"]=="central" and r["band"] in ("1","9")]

    def test_inputs(self):
        self.assertEqual(len(self.rows),72)
        for x in self.rows:
            self.assertTrue(0 < x["actual"] < 1)
            self.assertTrue(0 < x["hp"] < x["balance"] < 1)
            self.assertTrue(0 < x["both"] < 1)
            self.assertGreater((x["T_ratio"]-1)*(x["swapped_T"]-x["balance"]),0)
            if x["rho_ratio"]==1:
                self.assertEqual(x["balance"],x["swapped_rho"])
                self.assertEqual(x["both"],x["swapped_T"])
        for pin in self.pins:
            self.assertAlmostEqual(matched(self.rows,pin)["T"],float(pin["T"]),places=9)
        with self.assertRaises(ValueError):
            matched(self.rows[1:],self.pins[0])

    def test_contrast(self):
        results = list(compare(DATA))
        self.assertEqual(read(DATA/"atomic_delta.csv"),results)
        self.assertEqual(len(results),6)
        for row in results:
            a,b = [matched(self.rows,p) for p in self.pins if float(p["target"])==row["target"]
                   and int(p["band"])==row["band"]]
            self.assertAlmostEqual(row["remaining"],((b["balance"]-a["both"])+
                                                      (b["both"]-a["balance"]))/2,places=14)
            self.assertAlmostEqual(row["temperature"]-row["density"],
                                   ((a["swapped_T"]-a["swapped_rho"])+
                                    (b["swapped_rho"]-b["swapped_T"]))/2,places=14)
            self.assertLess(abs(row["balance"]-row["hp"]),3e-10)
