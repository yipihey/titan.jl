"""Manufactured flows and the common-radius compression passage."""
import csv
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_compression import R_SUN, rates, peak, passage

DATA = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock/front/paired/compression"


def read(name):
    with (DATA/(name+".csv")).open() as f:
        return [{k:v if k in ("grid","field") else float(v) for k,v in r.items()}
                for r in csv.DictReader(f)]


class Compression(unittest.TestCase):
    def test_homology(self):
        r = [0.,1.,1.125,2.,8.]
        c,s = rates(r,[-2*x for x in r])
        self.assertEqual(c,[6.]*4)
        self.assertEqual(s,[0.]*4)
        self.assertEqual(peak(r,c)["width"],8/R_SUN)
        with self.assertRaises(ValueError):
            peak(r,s)
        with self.assertRaises(ValueError):
            rates(r,[1.]*5)

    def test_integral(self):
        r = [0.,1.,2.,2.2,3.5]
        u = [0.,-1.,-3.,-5.,-4.]
        c,s = rates(r,u)
        self.assertTrue(math.isclose(sum(v*(b**3-a**3)/3 for v,a,b in zip(c,r,r[1:])),
                                     -u[-1]*r[-1]**2))
        self.assertEqual(peak(r,s)["shell"],3)
        self.assertEqual(peak(r,s)["cells"],1)

    def test_passage(self):
        events = read("events")
        intervals = read("passage")
        self.assertEqual(intervals,list(passage(events)))
        self.assertEqual(len(intervals),6)
        for row in intervals:
            self.assertTrue(row["lower"]<row["seconds"]<row["upper"])
        for field in ("compression","shear"):
            a,b,c = [x for x in intervals if x["field"]==field]
            self.assertLess(max(b["upper"],c["upper"]),a["lower"])
        for r in read("early"):
            if r["field"]=="compression":
                self.assertEqual(r["origin"],1)
                self.assertAlmostEqual(r["width"],4.06561083560145)
        self.assertEqual([r["steps"] for r in read("overlap")],[197.]*6)
