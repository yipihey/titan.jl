import math
import unittest

from check_lw_absorption import C, isolated


class AbsorptionTests(unittest.TestCase):
    def test_thin_and_zero(self):
        self.assertEqual(isolated(1.,2.,3.,0.,4.),(0.,0.,0.))
        # Tiny optical depth must survive cancellation in 1-exp(-x).
        depth,fixed,relaxed = isolated(1.,1.,1.,1e-20/C,1.)
        self.assertGreater(relaxed,0)
        self.assertEqual(depth,fixed)
        self.assertEqual(relaxed,fixed)

    def test_one_absorption_time(self):
        depth,fixed,relaxed = isolated(1.,2.,3.,.5/C,9.)
        # One rounding in the reciprocal opacity, then multiplication.
        for value,expected in ((depth,1.),(fixed,.5),(relaxed,.5*(1-math.exp(-1)))):
            self.assertAlmostEqual(value,expected,delta=2*math.ulp(expected))

    def test_stiff_energy_bound_and_sign(self):
        for delta in (-4.,4.):
            _,fixed,relaxed = isolated(1e6,2.,3.,4.,delta)
            self.assertEqual(relaxed,delta/18)
            self.assertGreater(abs(fixed),abs(relaxed))

    def test_gain_is_not_absorption(self):
        with self.assertRaises(ValueError):
            isolated(1.,2.,3.,-1.,4.)
