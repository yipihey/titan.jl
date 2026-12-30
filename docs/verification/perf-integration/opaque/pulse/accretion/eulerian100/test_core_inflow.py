import math
import unittest

from core_inflow import profile
from profiles import MSUN, RSUN


class CoreInflow(unittest.TestCase):
    def setUp(self):
        self.r = [a*RSUN for a in (0, .1, .15, .3, .5)]
        self.m = [4*math.pi/3*x**3 for x in self.r]
        self.u = [-x*1e-5 for x in self.r]

    def test_homology(self):
        for sign in (1,-1):
            u = [sign*v for v in self.u]
            row, = profile((self.m,self.r,u,[1.]*4),(.12,))
            self.assertAlmostEqual(row[1]*MSUN/(.12*RSUN)**3,4*math.pi/3)
            for j,s in ((1,2),(2,6)):
                r,rate,flux,growth = row[s:s+4]
                self.assertAlmostEqual(r,self.r[j]/RSUN)
                self.assertAlmostEqual(rate,sign*3e-5)
                self.assertAlmostEqual(growth/rate,1.)
                self.assertAlmostEqual(flux*MSUN/self.m[j]/rate,1.)

    def test_bad_profile(self):
        for radius in (0.,.025,.6):
            with self.assertRaises(ValueError):
                list(profile((self.m,self.r,self.u,[1.]*4),(radius,)))
        for data in ((self.m,self.r,self.u,[1.,1.,1.,2.]),
                     (self.m,self.r,[1.,*self.u[1:]],[1.]*4)):
            with self.assertRaises(ValueError):
                list(profile(data,(.12,)))
