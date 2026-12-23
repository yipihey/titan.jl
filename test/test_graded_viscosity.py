"""Independent limits and regression checks for the heating comparison."""
from math import pi, sqrt
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_viscosity import R_SUN, Snapshot, compare, heat, moments, records


class Viscosity(unittest.TestCase):
    def test_strain(self):
        a = dict(r=1,u=-1)
        b = dict(r=2,u=-2,rho=1)
        self.assertEqual(heat(a,b),0)  # Homologous compression
        b["u"] = -4
        # div = -45/(7 R), shear = -1.5/R, delta(u/r) = -1/R
        expected = (4/3)*4*(45/7)*1.5*4*pi*1.5**3*R_SUN**2
        self.assertAlmostEqual(heat(a,b)/expected,1)
        self.assertEqual(heat(dict(a,u=1),dict(b,u=4)),0)

    def test_uniform_layer(self):
        for radii,p in (([1,4],[3]),([1,2,4],[1,2])):
            self.assertEqual(moments(radii,p),(3,2.5,sqrt(0.75)))

    def test_linear_power(self):
        samples = [Snapshot(i,i,22+i/10,[1,2],[2*i],0,str(i)) for i in range(8)]
        for stride in (1,2):
            rows = list(compare(samples,stride))
            self.assertEqual(len(rows),6)
            self.assertAlmostEqual(rows[-1]["erg"],35)
        with self.assertRaises(ValueError):
            list(compare(samples[:3]+samples[4:]))

    def test_archive(self):
        rows = records(ROOT/"docs/verification/graded-start/quarter/sonic/dense/jump/layer/refinement/matched.csv")
        self.assertEqual(len(rows),18)
        for r in rows:
            self.assertTrue(0<float(r["fraction"])<=1)
            self.assertTrue(float(r["erg_s"])>0)
            self.assertNotEqual(r["sha0"],r["sha1"])
        ends = [r for r in rows if r["logn"]=="22.6"]
        self.assertEqual([r["nz"] for r in ends],["101","137","209"])
        for r in ends:
            self.assertLess(abs(float(r["stride2_erg"])/float(r["erg"])-1),0.0014)
        self.assertAlmostEqual(float(ends[2]["erg"])/float(ends[1]["erg"]),0.853,places=3)
