"""Independent energy derivative and checked cloud histories."""
from math import fsum,pi
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_gravity import G,records,split

DATA = ROOT/"docs/verification/graded-start/quarter/sonic/dense/jump/layer/refinement"
PARTS = ("density","geometry","potential")


class Gravity(unittest.TestCase):
    def test_binding_energy(self):
        # Transfer mass from the left shell to the right. All other terms
        # in the nodal potential ledger are constant. U is quadratic.
        r = [1,2,5]
        m = [2,7,15]
        halo = 0.75
        def binding(delta):
            enclosed = [2,7-delta,15]
            weights = [(5-delta)/2,6.5,(8+delta)/2]
            return G*fsum(w*(-m_i/x+2*pi*halo*x*x/3)
                          for w,m_i,x in zip(weights,enclosed,r))
        jump = (binding(1)-binding(-1))/2
        for u,rate in ((-3,-5),(3,5),(0,0)):
            terms = split(r,m,u,rate,halo)
            total = fsum(terms[k] for k in PARTS)
            self.assertAlmostEqual((total+terms["momentum"])*13/G,-rate*jump/G,places=11)

    def test_uniform_gas(self):
        # rho=3/(4 pi), m=r^3, u=1 and F=3r^2. No density mismatch.
        terms = split([1,2,4],[1,8,64],1,12,0)
        self.assertEqual(terms["density"],0.)
        self.assertAlmostEqual(terms["geometry"]/G,3/7)
        self.assertAlmostEqual(terms["potential"]/G,-1.)

    def test_archive(self):
        rows = records(DATA/"gravity.csv")
        radial = [r for r in records(DATA/"common.csv") if r["band"]=="all"]
        mass = records(DATA/"mass.csv")
        self.assertEqual(len(rows),18)
        for row,ref in zip(rows,radial,strict=True):
            for field in ("nz","logn","sha0","sha1","fraction"):
                self.assertEqual(row[field],ref[field])
            self.assertLess(float(row["max_relative_error"]),1.1e-13)
            self.assertEqual(row["native"],ref["gravity_work"])
            for prefix in ("","mass_"):
                actual = float(row[prefix+"native"])
                predicted = fsum(float(row[prefix+k]) for k in PARTS)
                self.assertAlmostEqual(predicted/1e42,actual/1e42,places=12)
            if row["logn"]=="22.6":
                expected = fsum(float(r["gravity_work"]) for r in mass
                                if r["nz"]==row["nz"] and r["linear"]=="0"
                                and float(r["lo_Msun"])>=0.0018)
                self.assertAlmostEqual(float(row["mass_native"])/expected,1,places=12)
