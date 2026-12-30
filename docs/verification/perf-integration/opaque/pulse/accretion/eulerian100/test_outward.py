import math
import unittest

from frozen_ramp import project
from outward import compare, extend
from spacing import profile, H


class OutwardGrid(unittest.TestCase):
    def setUp(self):
        self.r = [math.exp(H*(j-144)*(1 if j<=144 else 4)) for j in range(210)]
        self.data = profile(self.r,.01)

    def test_unchanged_boundaries(self):
        for blocks in (1,2,3):
            for graded in (False,True):
                r = extend(self.r,blocks,graded)
                self.assertEqual(len(r),210+3*blocks)
                self.assertEqual(r[:145],self.r[:145])
                self.assertEqual(r[144+8*blocks:],self.r[144+5*blocks:])
                if graded:
                    for i in range(8*blocks):
                        w = math.log(r[145+i]/r[144+i])
                        self.assertAlmostEqual(w/H,1+3*(i+.5)/(8*blocks))
                trial = project(self.data,r,"infall")
                for a,b in zip(trial,profile(r,.01)):
                    for x,y in zip(a,b):
                        self.assertTrue(math.isclose(x,y,rel_tol=1e-12))

    def test_fixed_interval(self):
        rows = list(compare(self.data))
        self.assertEqual(len(rows),13)
        self.assertEqual(len({row[3] for row in rows}),1)
