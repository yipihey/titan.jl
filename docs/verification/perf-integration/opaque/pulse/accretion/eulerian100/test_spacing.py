import math
import unittest

from gravity import audit
from spacing import H, band_jumps, flow, measure, point_limit


class SpacingTests(unittest.TestCase):
    def test_mass_and_domain(self):
        for case in ("jump","delayed","ramp","fine","coarse"):
            for n in (1,4):
                (_,r,u,rho),band = flow(case,n,H)
                self.assertAlmostEqual(r[band.start],1.)
                self.assertAlmostEqual(r[band.stop], math.exp(20*H))
                for j in band:
                    transit = (2/3)*(r[j+1]**1.5-r[j]**1.5)/math.sqrt(2)
                    volume = 4*math.pi/3*(r[j+1]**3-r[j]**3)
                    self.assertAlmostEqual(rho[j]*volume/transit,4*math.pi*math.sqrt(2)*1e-12/6.67430e-8)
                    self.assertAlmostEqual(u[j]**2/2,1/r[j])

    def test_point_mass_limit(self):
        # Repeat with 100 times less gas to test insensitivity to gas gravity.
        for case in ("jump","ramp","coarse"):
            for gas in (1e-12,1e-14):
                data,band = flow(case,1,H,gas)
                for j in band:
                    work,_,gap,_ = audit(*data,[j])
                    self.assertAlmostEqual(sum(point_limit(data,j)), gap/work, delta=1e-9)

    def test_refinement_orders(self):
        for case, expected in (("jump",1), ("delayed",1), ("ramp",2), ("coarse",2)):
            a,b = (measure(case,n,H) for n in (8,16))
            self.assertAlmostEqual(math.log2(a[6]/b[6]), expected, delta=.05)
            self.assertAlmostEqual(math.log2(a[-1]/b[-1]), 2, delta=.05)

    def test_width_orientation(self):
        # First-order term in the geometry error is 5/4 times (outer - inner).
        tiny = H/1024
        data,band = flow("jump",1,tiny)
        geom,_ = point_limit(data,band.start)
        self.assertAlmostEqual(geom/(3*tiny),1.25,delta=.001)
        jumps = {(p,j):gap for p,j,_,_,gap,_,_ in band_jumps()}
        for p in (2,4):
            self.assertLess(jumps[p,117],0.)
            self.assertGreater(jumps[p,141],0.)
            self.assertEqual(jumps[p,145],jumps[1,145])

    def test_equal_cost_control(self):
        delayed, ramp = (measure(case,1,H) for case in ("delayed","ramp"))
        self.assertEqual(delayed[2],ramp[2])
        self.assertLess(ramp[6],delayed[6])
        self.assertLess(abs(ramp[-1]),abs(delayed[-1]))
