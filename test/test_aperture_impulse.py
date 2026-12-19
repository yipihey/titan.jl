"""Analytic checks for endpoint impulses and the stage reconstruction."""
import unittest

from aperture_impulse import Point, interpolate, interval, velocity_terms, viscous_face
from check_aperture_impulse import reduce_step
from check_cloud_momentum import B, C, GAMMA
from force_window import TERMS


class TestFaceImpulse(unittest.TestCase):
    def test_uniform_translation_with_mass_change(self):
        # Δ(M u) is 12 in spite of no acceleration.
        parts = velocity_terms(1.,4.,4.,4.,dict(net=12.,advection=12.))
        self.assertEqual(parts["mass"],-parts["advection"])
        self.assertEqual(parts["gap"],0.)
        with self.assertRaises(ValueError):
            velocity_terms(0.,4.,4.,4.,dict(net=12.))

    def test_partial_intervals_and_low_clocks(self):
        # Constant mass, constant pressure force, linearly growing u.
        force = {k:4. if k in ("pressure","net") else 0. for k in TERMS}
        clock = {i:dict(step=i,time_s=2.**50,time_lo_s=i/64) for i in range(5)}
        data = {i:{1:Point(2.,i/32,force,4.,-4.)} for i in clock}
        for f in (.5,1.):
            start = (clock[0],clock[1],f)
            stop = (clock[3],clock[4],.75)
            r = interval(data,clock,1,start,stop)
            self.assertEqual(r["duration"],(3.75-f)/64)
            self.assertEqual(r["change"],r["pressure"])
            self.assertEqual(r["shared_viscosity"],-r["duration"])
            self.assertEqual(r["absolute_gap"],0.)
        with self.assertRaises(ValueError):
            interpolate(data[1][1],data[2][1],1.1)

    def test_tensor_force_is_zero_in_homologous_collapse(self):
        r = [0.,1.,2.,3.,4.]
        q = dict(r=r,u=[-2*x for x in r],rho=[2.,1.,1.,1.])
        h = dict(cq1=0.,cq2=1.,av_zone=2.,cqvis=4/3,hydrostatic=False)
        for stride in (1,2):
            self.assertEqual(viscous_face(h,q,2,stride)[1],0.)
        # Activating the outer stress accelerates the inner face inward.
        q["u"][-1] = -12.
        wide = viscous_face(h,q,2,2)[1]
        self.assertLess(wide,0.)
        h["av_zone"] = 1.
        self.assertEqual(viscous_face(h,q,2,2)[1],wide/4)
        h["cq1"] = 1.
        with self.assertRaises(ValueError):
            viscous_face(h,q,2,2)

    def test_constant_force_over_both_stages(self):
        # Unit mass and unit net acceleration, constant powers.
        base = dict(old_g=1.,new_g=1.,eval_g=1.,gravity=-2.,pressure=3.,gas=2.,turb=1.,
                    advection=0.,viscosity=0.,radiation=0.,excess_accel=0.,
                    compression=8.,correction=-4.,visc_heat=0.)
        a = dict(base,old_u=0.,new_u=GAMMA,h=GAMMA)
        b = dict(base,old_u=GAMMA+B*GAMMA,new_u=1.,h=C)
        r = reduce_step(a,b,1.)
        self.assertAlmostEqual(r["change"],r["net"])
        self.assertAlmostEqual(r["correction"],-4.)
        self.assertAlmostEqual(r["pressure_roundoff"],0.)
        b["pressure"] = 4.
        with self.assertRaises(ValueError):
            reduce_step(a,b,1.)
