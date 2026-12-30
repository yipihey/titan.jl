"""PYTHONPATH=scripts python3 -B -m unittest discover -s "$D" -p test_precursor.py"""
import math
import unittest
from pathlib import Path

from compare import rows
from work_split import split

ROOT = Path(__file__).parent/"precursor"


class PrecursorTests(unittest.TestCase):
    def test_work_identity(self):
        for u in (0.,1e-9,-1e-9,1.,-1.,-200.,200.):
            for gap in (-10.,0.,10.):
                a,q = split(gap,2.,u,4.)
                self.assertAlmostEqual(2*(u*a+q),-gap)
                if u == 0:
                    self.assertEqual(a,0)
                for delta in (-.01,.01):
                    self.assertLess(a*a+q*q/4,(a+delta)**2+(q-u*delta)**2/4)

    def test_mechanical_sign(self):
        r = next(x for x in rows(ROOT/"mechanical.csv")
                 if x["step"]=="7214" and x["zone"]=="133")
        data = [x for x in rows(ROOT/"split.csv")
                if x["step"]=="7214" and x["face"] in ("133","134")]
        self.assertEqual(len(data),2)
        self.assertTrue(math.isclose(sum(float(x["heat_only"]) for x in data)/2,
                                     float(r["grav_heat"]),rel_tol=1e-8))
        self.assertGreater(float(r["h2_heat"]),0)

    def test_attempts(self):
        checks = list(rows(ROOT/"retries.csv"))
        self.assertEqual(len(checks),8)
        for i,row in enumerate(checks):
            self.assertEqual(float(row["weighted"])<=1.2,i==7)
            self.assertAlmostEqual(float(row["weighted"]),float(row["raw"])*float(row["weight"]))

    def test_controlled_endpoints(self):
        data = list(rows(ROOT/"steps.csv"))
        self.assertEqual(len(data),6)
        endpoints = [r for r in data if r["i"]==r["n"]]
        self.assertEqual(len({(r["time"],r["time_lo"]) for r in endpoints}),1)
        for n in ("1","2"):
            on,off = (next(r for r in endpoints if r["n"]==n and r["correct"]==flag)
                      for flag in ("true","false"))
            self.assertLess(float(on["dT133"]),0)
            self.assertGreater(float(off["dT133"]),0)
            self.assertLess(abs(float(on["E131"])-float(off["E131"])),2e-10)
            self.assertTrue(all(float(r["closure"])<=1e-6 for r in data))
