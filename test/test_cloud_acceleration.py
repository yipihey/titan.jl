import math
import unittest

from check_cloud_acceleration import curvature_limit


class CurvatureLimitTests(unittest.TestCase):
    def test_constant_curvature(self):
        # Error proportional to h². Changing h alone must leave the
        # predicted dimensional duration invariant until the shrink cap.
        for h in (.25,.5,1.,1.5):
            self.assertAlmostEqual(h*curvature_limit(h,h*h,.5,.25),.9)

    def test_accelerating(self):
        # A factor of four in normalized curvature at each step halves
        # the timescale. The accepted error stayed constant.
        self.assertAlmostEqual(curvature_limit(.5,.25,1.,.25),.9)

    def test_native_shrink_floor(self):
        self.assertEqual(curvature_limit(.1,1.,1.,1.),.5)

    def test_missing_or_zero_history(self):
        for args in ((1.,1.,0.,1.),(1.,1.,1.,0.),(1.,0.,1.,1.)):
            self.assertEqual(curvature_limit(*args),math.inf)
