"""Independent spherical stress, work and radial indexing checks."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_viscosity import summary


class TestViscosity(unittest.TestCase):
    def setUp(self):
        self.h = dict(cqvis=4/3,cq1=0.,cq2=1.,av_zone=2.)
        self.diag = dict(step=1,nz=3,j_hydrostatic=2,j_surface=3,has_protostar=1)
        self.rows = [dict(step=1,zone=i,r=i,u=0.,rho=1.,mass=1.,cs=1.,
                          heat=0.,stress=0.,work=0.,power=0.) for i in range(1,4)]

    def evaluate(self):
        return summary(self.rows,self.diag,self.h)

    def test_compression(self):
        # The second shell has strain -3/4, divergence -12/7.
        q = 48/7
        heat = 4*math.pi*1.5**3*q/2
        self.rows[1].update(u=-1.,stress=q,heat=heat,work=-heat)
        a = self.evaluate()
        self.assertEqual((a["peak"],a["effective_shells"],a["core_share"],a["surface_share"]),(2,1.,0.,1.))
        self.assertEqual(a["relative_gap"],0.)
        self.assertAlmostEqual(a["heat_error"],0.)
        self.assertAlmostEqual(a["stress_error"],0.)
        self.rows[1]["work"] *= -1
        self.assertEqual(self.evaluate()["relative_gap"],1.)

    def test_boundary_work(self):
        # Outer inflow without an outer momentum row.
        q = (4/3)*4*(27/19)*(2.5/3)
        power = 4*math.pi*9*q
        self.rows[2].update(u=-1.,stress=q,heat=power,power=power)
        a = self.evaluate()
        self.assertAlmostEqual(a["heat_error"],0.)
        self.assertAlmostEqual(a["stress_error"],0.)
        self.assertEqual(a["relative_gap"],0.)

    def test_homologous_and_empty(self):
        for s in self.rows:
            s["u"] = -s["r"]
        self.diag.update(has_protostar=0,j_surface=1)
        a = self.evaluate()
        self.assertEqual((a["stress_error"],a["heat_error"]),(0.,0.))
        self.assertIsNone(a["effective_shells"])
        self.assertIsNone(a["peak"])
        self.assertIsNone(a["surface_share"])
        self.rows[1]["heat"] = -1.
        self.assertIsNone(self.evaluate()["peak_share"])

    def test_invalid(self):
        for key in ("heat","stress","power","zone","step"):
            previous = self.rows[0][key]
            self.rows[0][key] += 1
            with self.assertRaises(ValueError):
                self.evaluate()
            self.rows[0][key] = previous
        self.rows.pop()
        with self.assertRaises(ValueError):
            self.evaluate()


if __name__=="__main__":
    unittest.main()
