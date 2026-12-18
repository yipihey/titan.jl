"""Uneven time samples around a turbulent stop."""
from fractions import Fraction
import unittest

from check_precision_convection import forecast, native_stepsizes
from cloud_prefix import clock_after
from check_turbulent_stop import integrate


class Stop(unittest.TestCase):
    def test_native_quarters(self):
        # Trial step 1489. The final two durations straddle dt/4.
        t=(137410721123562.58,0.004165305871367764)
        dt=44859.561525291014
        h=native_stepsizes(t,dt,4)
        self.assertGreater(h[2],dt/4)
        self.assertLess(h[3],dt/4)
        now=t
        for i,step in enumerate(h,1):
            now=clock_after(now,step)
            self.assertEqual(now,clock_after(t,dt*i/4))

    def test_affine_speed(self):
        # The last three states are at −7, −4 and 0 seconds. The
        # earliest positive declining face reaches zero after 2 s.
        old = [[0,1,9,12,6],[0,2,6,9,2],[0,3,2,5,0]]
        for model in ("linear","quadratic"):
            self.assertEqual(forecast(old,3,4,model),(2,2))

    def test_curvature_and_turnaround(self):
        # v = (2−t)(6−t), sampled at −3, −2 and 0 seconds.
        old = [[45],[32],[12]]
        self.assertEqual(forecast(old,1,2,"quadratic"),(2,0))
        self.assertEqual(forecast(old,1,2,"linear"),(1.2,0))
        # v = (t−1)^2 + 1 has no zero.
        self.assertIsNone(forecast([[17],[10],[2]],1,2,"quadratic")[1])

    def test_power(self):
        t = Fraction(2**47)
        h = Fraction(1,1024)
        self.assertEqual(integrate([t,t+h,t+4*h],[-6,-4,0]),-11/1024)
        with self.assertRaises(ValueError):
            integrate([t,t],[-6,-4])
        with self.assertRaises(ValueError):
            integrate([t,t+h],[0,float("nan")])


if __name__=="__main__":
    unittest.main()
