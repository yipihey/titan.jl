"""Verify matched checkpoints and the kinetic part of the TR-BDF2 gas correction."""
import csv
from fractions import Fraction
import math
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/quarter/collapse/heating/stages"
STEPS = {522,549,568}


def rows(name):
    with (DATA/(name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


class Temporal(unittest.TestCase):
    def test_replays(self):
        for name in ("inputs","states","work"):
            self.assertCountEqual([int(r["step"]) for r in rows(name)],STEPS)
        self.assertCountEqual([(int(r["step"]),r["point"]) for r in rows("stages")],
                              [(i,point) for i in STEPS for point in ("midpoint","endpoint")])
        for r in rows("states"):
            for key in ("max_rho","max_T","max_K","max_u","max_xH2","max_pop"):
                self.assertEqual(float(r[key]),0)
        for r in rows("work"):
            self.assertEqual(r["matched"],"true")
        for r in rows("stages"):
            for k in ("thermal","relative"):
                self.assertTrue(0<=float(r[k])<=1e-6)

    def test_budget(self):
        pins = {int(r["step"]):r for r in rows("inputs")}
        endpoints = {(int(r["step"]),int(r["k"])):r for r in rows("endpoints")}
        budget = rows("budget")
        self.assertCountEqual([(int(r["step"]),int(r["k"])) for r in budget],
                              [(i,k) for i in STEPS for k in range(1,7)])
        for row in budget:
            i,k = int(row["step"]),int(row["k"])
            a,b = endpoints[i-1,k],endpoints[i,k]
            self.assertEqual((a["sha"],b["sha"]),(pins[i]["start"],pins[i]["stop"]))
            clock = lambda r: Fraction(float(r["time"]))+Fraction(float(r["time_lo"]))
            v = {key:float(value) for key,value in row.items()}
            self.assertEqual(clock(b)-clock(a),Fraction(v["dt"]))
            self.assertEqual(v["temporal"],v["tr"]+v["bdf"]+v["history"])
            self.assertTrue(math.isclose(v["history"],v["stable"],rel_tol=3e-12))
            self.assertEqual(v["discrepancy"],0.)
            if k==1:
                self.assertLess(v["temporal"],0.)
                for field,key,limit in (("kinetic","spatial",0.00331),("compression","compression",0.00157)):
                    trapezoid = 0.5*v["dt"]*(float(a[field])+float(b[field]))
                    self.assertLess(abs(trapezoid/v[key]-1),limit)
