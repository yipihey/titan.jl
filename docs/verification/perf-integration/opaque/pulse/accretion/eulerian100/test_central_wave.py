import math
import unittest

from central_wave import sample,continuity


class CentralWave(unittest.TestCase):
    def test_regular_origin(self):
        r = [0.,1.,3.]
        u = [0.,-.5,-1.5]
        state = (r,u,[1.,1.],[10.,10.])
        self.assertEqual(sample(state,2,2.),(-1.,-1.,0.,1.,0.,10.,0.))
        u[0]=1.
        with self.assertRaises(ValueError):
            sample(state,2,2.)

    def test_integrated_density(self):
        # u/r changes linearly from contraction to expansion.
        times = [0.,.25,1.]
        points = [(t,2*t-1,0.,0.,math.exp(3*t*(1-t))) for t in times]
        for measured,estimated in continuity(points):
            self.assertAlmostEqual(measured,estimated)
        with self.assertRaises(ValueError):
            list(continuity(points[::-1]))
