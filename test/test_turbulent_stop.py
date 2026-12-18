"""Uneven time samples around a turbulent stop."""
from fractions import Fraction
import unittest

from check_precision_convection import forecast, forecasts, native_stepsizes
from cloud_prefix import clock_after
from check_turbulent_stop import integrate
from check_stop_history import ratios
from check_stop_quadrature import integral


class Stop(unittest.TestCase):
    def test_stop_quadrature(self):
        # The area of a unit triangle of duration 3 is 1.5. Any
        # subdivision landing on its corner must preserve that area.
        for grid in ([3.],[3.,4.],[.25,1.,2.5,3.,4.]):
            self.assertAlmostEqual(integral(grid,3.),1.5)
        self.assertGreater(integral([4.],3.),1.5)
        self.assertGreater(integral([4.],1.),.5)
        with self.assertRaises(ValueError):
            integral([2.,2.],1.)

    def test_mixing_uses_mean_sound_speed(self):
        # Opposite bulk velocities, sound speeds of 2 and 4 km/s.
        obs=dict(u_left=-1.,mach_left=.5,u_right=1.,mach_right=.25)
        w=1e-5*3e5
        mix,mach=ratios(w,obs)
        self.assertEqual((mix,mach),(1.,w/4e5))
        with self.assertRaises(ValueError):
            ratios(3.,dict(obs,mach_right=0.))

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

    def test_prediction_beyond_retry(self):
        old=[[0,5,0],[0,4,0],[0,3,0]]
        # Both forecasts fall before the proposal but beyond the accepted
        # duration. A zero after an early retry cannot verify the prediction.
        for r in forecasts(4,4.,2.,old,[0,0,0],1.,1.):
            self.assertEqual((r["stops"],r["would_cap"],r["within_step"],r["match"]),(1,1,0,0))

    def test_signed_speed_is_distinct_from_rest(self):
        old=[[0,3,0],[0,2,0],[0,1,0]]
        for r in forecasts(4,2.,2.,old,[0,-1e-22,0],1.,1.):
            self.assertEqual((r["stops"],r["would_cap"],r["match"]),(0,1,0))
        for r in forecasts(4,2.,2.,old,[0,0,0],1.,1.):
            self.assertEqual((r["stops"],r["would_cap"],r["match"]),(1,1,1))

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
