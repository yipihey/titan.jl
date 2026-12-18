import math
import unittest

from check_parcel_absorption import path_bounds, response


class Sphere(unittest.TestCase):
    def test_crossing(self):
        for a in [-0.5,0.,1e-16,0.1,1.,1000.]:
            for s in [0.,1.,100.]:
                for distance in [0.,0.25,1.]:
                    expected=-math.expm1(-a*distance)/a if a else distance
                    self.assertEqual(path_bounds(a,s,1.,distance),(expected,expected))

    def test_radial_solution(self):
        # At the centre each ray has exactly one radius to travel.
        for a in (-0.2,0.,0.1,30.):
            expected=-math.expm1(-2*a)/a if a else 2.
            self.assertEqual(path_bounds(a,0.,2.,math.inf),(expected,expected))
        for tau in [1e-20,0.4,1.,40.]:
            lo,hi,_=response([(tau,0.,1.)],1.,math.inf,[tau])
            self.assertEqual(lo,hi)
            self.assertAlmostEqual(lo/-math.expm1(-tau),1.)

    def test_scattering(self):
        # With no absorption and sR = 1/4 the isotropic random flight
        # is longer than one radius but bounded by the geometric series.
        lo,hi=path_bounds(0.,0.25,1.,math.inf)
        self.assertEqual(lo,1.)
        self.assertAlmostEqual(hi,math.expm1(0.25)/0.25)
        self.assertEqual(path_bounds(0.,0.25,1.,1.01),(1.,1.01))
        self.assertEqual(path_bounds(1e-5,1e5,1.,math.inf)[1],1./1e-5)
        self.assertEqual(path_bounds(-0.1,0.1,1.,math.inf)[1],1./0.9)
        with self.assertRaises(ValueError):
            path_bounds(-2.,2.,1.,math.inf)

    def test_signed_sources(self):
        lo,hi,absolute=response([(1.,0.,0.5),(1.,0.,0.5)],1.,math.inf,[1.,-1.])
        self.assertEqual((lo,hi),(0.,0.))
        self.assertAlmostEqual(absolute,2*(1-math.exp(-1.)))
        lo,hi,absolute=response([(0.,1.,1.)],1.,math.inf,[-1.])
        self.assertLess(lo,hi)
        self.assertEqual(absolute,-lo)


if __name__=="__main__":
    unittest.main()
