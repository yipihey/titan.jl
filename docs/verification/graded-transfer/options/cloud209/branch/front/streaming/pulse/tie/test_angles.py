import unittest
from math import exp
from angles import moments


class FormalSolution(unittest.TestCase):
    def test_equilibrium(self):
        for n in (0, 1, 8):
            for chi, s in [(0., 99.), (3., 2.)]:
                j,h = moments([(1.,chi,s),(2.,chi,s)],1,2.,n)
                self.assertAlmostEqual(j,2.)
                self.assertEqual(h,0.)

    def test_uniform_sphere(self):
        # I+ = S + (Iext-S) exp(-2 chi R mu) at the surface.
        s, bath, t = 4., 1., 1.5
        j = (s+bath + (bath-s)*(1-exp(-t))/t)/2
        h = (s-bath)*(0.5-(1-(1+t)*exp(-t))/t**2)/2
        for n, count, tol in [(0, 400, 1e-4), (8, 100, 1e-7)]:
            shells = [(i/count,t/2,s) for i in range(1,count+1)]
            a,b = moments(shells,count,bath,n)
            self.assertAlmostEqual(a,j,delta=tol)
            self.assertAlmostEqual(b,h,delta=tol)

    def test_dark_transparent_exterior(self):
        # The same luminous sphere seen outside should conserve 4πr² F.
        shells = [(1.,3.,2.), (5.,0.,0.)]
        _,h1 = moments(shells,1,0.,64)
        _,h2 = moments(shells,2,0.,64)
        self.assertAlmostEqual(h1,25*h2,places=7)

    def test_archived_rays(self):
        from pathlib import Path
        from angles import rows
        root = Path(__file__).resolve().parent
        angular = root/"angular"
        verified = {r["step"]:r["sha256"] for r in rows(root.parent/"exchange/inputs.csv")}
        sources = rows(angular/"inputs.csv")
        for r in sources:
            self.assertEqual(verified[r["step"]],r["sha256"])
        native = {r["step"]:r for r in rows(angular/"formal.csv")}
        self.assertEqual(set(native),{r["step"] for r in sources})
        for r in rows(angular/"quadrature.csv"):
            if r["divisions"] == "0":
                f = native.pop(r["step"])
                self.assertEqual(f["zone"],r["zone"])
                for key,field in [("h_constant","h_static"),("L_constant","L_static"),
                                  ("h_bezier","h_vef")]:
                    self.assertAlmostEqual(float(f[key])/float(r[field]),1.,places=12)
        self.assertFalse(native)
