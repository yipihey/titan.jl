import math
import unittest

from face_refinement import average, fit, mismatch, power_average, power_fit


class FaceRefinement(unittest.TestCase):
    def test_volume_quadratic(self):
        # Integral of 3 - 2x + 3x² on three unequal intervals.
        x = [-.2, 0., .3, .7]
        primitive = lambda t: 3*t-t*t+t**3
        d = [(primitive(b)-primitive(a))/(b-a) for a,b in zip(x,x[1:])]
        poly = fit(x,d)
        for actual, expected in zip(poly, (3.,-2.,3.)):
            self.assertAlmostEqual(actual, expected)
        self.assertAlmostEqual(average(poly, -.1, .2), (primitive(.2)-primitive(-.1))/.3)

    def test_power_mean_and_inverse(self):
        for p in (1.5, 3., 12.):
            r = [1.07**i for i in (-1,0,1,2)]
            def integral(a,b):
                return math.log(b/a) if p == 3 else (b**(3-p)-a**(3-p))/(3-p)
            d = [2+3*integral(a,b)/(b**3-a**3) for a,b in zip(r,r[1:])]
            for actual, expected in zip(power_fit(r,d), (2.,1.,p)):
                self.assertAlmostEqual(actual, expected)
            self.assertAlmostEqual(power_average(p,1.,1.07), d[1]-2)
        with self.assertRaisesRegex(ValueError, "log grid"):
            power_fit([.9,1.,1.1,1.2], d)

    def test_smooth_infall(self):
        # For rho=r^-1.5 the volume average is 2/(rL^1.5 + rR^1.5).
        errors = []
        for n in (1,2,4,8):
            r = [math.exp(.06*i/n) for i in (-1,0,1,2)]
            d = [2/(a**1.5+b**1.5) for a,b in zip(r,r[1:])]
            rec, geom, heat = mismatch(1e6, r, d, -1., 1.)
            errors.append(abs(rec+geom))
            self.assertLess(heat, 0.)
        for a,b in zip(errors,errors[1:]):
            self.assertAlmostEqual(math.log2(a/b), 2., delta=.05)
