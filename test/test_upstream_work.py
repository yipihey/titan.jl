from math import pi
import unittest

from check_cloud_energy import f32
from check_upstream_work import (carried_speed, check_faces, fraction_transport, half_width,
                                 kinetic, pressure)
from check_formation_work import Face
from cloud_acoustics import dual_mass


class UpstreamWork(unittest.TestCase):
    def test_pressure_from_two_turbulent_shells(self):
        # Constant turbulent pressure of 3. Gas pressures 9, 7, 3.
        s=dict(w=[3.]*4,rho=[.5]*3,r=[0.,1.,2.,3.])
        f=dict(cv_PtP=[f32(3/9),f32(3/7),1.],
               mom_pressure=[f32(dp*4*pi*j*j/dual_mass(s,j))
                             for j,dp in ((1,2.),(2,4.))])
        for j in (1,2):
            p,err=pressure(s,f,j,3)
            self.assertLessEqual(abs(p-3),err)
        f["cv_PtP"][0]=0.
        with self.assertRaises(ValueError):
            pressure(s,f,1,3)

    def test_spacing(self):
        self.assertEqual(half_width(-1.),2**-24)
        self.assertEqual(half_width(0.),2**-150)
        self.assertEqual(half_width(2**-149),2**-150)
        with self.assertRaises(ValueError):
            half_width(float("nan"))

    def test_kinetic_transport(self):
        s=dict(u=[0.,-2.,-4.,-6.,-8.],r=[0.,1.,2.,3.,4.])
        self.assertEqual(carried_speed(s,2),-3.)
        self.assertEqual(kinetic(s,2,-2.,-2.),0.)
        self.assertEqual(kinetic(s,2,-2.,-4.),1.)
        with self.assertRaises(ValueError):
            kinetic(s,2,1.,-2.)
        s["u"][3]=-3.
        self.assertEqual(carried_speed(s,2),-4.)
        self.assertEqual(kinetic(s,2,-2.,-2.),3.25)

    def test_advective_fraction(self):
        self.assertEqual(fraction_transport(.5,.5,.5,-3.,-8.),0.)
        self.assertEqual(fraction_transport(.5,.5,.25,-3.,-8.),-2.)
        self.assertEqual(fraction_transport(.5,.75,.5,-4.,-8.),-1.)

    def test_momentum_checks_at_both_faces(self):
        s=dict(u=[-2.*k for k in range(6)],r=list(range(6)))
        # Transported speeds are linear and mass flux is -1.
        f=dict(mom_gravity=[-1.]*4,mom_advection=[-2.]*4)
        faces=[Face(-1.,1.,1.,0.,0.,0.,0.)]*4
        check_faces(s,f,faces,3)
        f["mom_gravity"][1]=-2.
        with self.assertRaises(ValueError):
            check_faces(s,f,faces,3)
        f["mom_gravity"][1]=-1.
        f["mom_advection"][2]=2.
        with self.assertRaises(ValueError):
            check_faces(s,f,faces,3)
