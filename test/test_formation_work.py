"""Independent checks of the spherical work and time quadrature."""
from math import pi
import unittest

from check_formation_work import G, M_SUN, gravity_work, integrate, kinetic_flux, weights


def sphere(stride):
    # Uniform sphere with M(r)=r³, moving inward only at r=1.
    return {i:dict(radius_cm=i/stride,mass_sun=(i/stride)**3/M_SUN,
                   rho=3/(4*pi),u_cm_s=-float(i==stride))
            for i in range(1,4*stride+1)}


class Mechanical(unittest.TestCase):
    def test_nodal_jump_and_mass_split(self):
        # At r=1 the dual mass is 4, g=G, the nodal jump is 2G and
        # the inward mass flow is 3. The correction is (6-4)G.
        halo=dict(r_tab=[4.],rho_tab=[0.],phi_tab=[0.])
        for stride in (1,2):
            a,b=gravity_work(sphere(stride),halo,2,stride)
            self.assertAlmostEqual(a.rate,-3.)
            self.assertAlmostEqual(a.dual,4.)
            self.assertAlmostEqual(a.gravity/G,1.)
            self.assertAlmostEqual(a.transport/G,-1/8)
            self.assertAlmostEqual(a.potential/G,3/8)
            self.assertAlmostEqual(a.correction/G,2/8)
            self.assertAlmostEqual(b.correction/G,14/8)
            self.assertEqual(b.rate,0.)

    def test_halo_and_stencil(self):
        # The halo adds G to g and G to the jump at r=1.
        halo=dict(r_tab=[4.],rho_tab=[3/(4*pi)],phi_tab=[-8*G])
        a=next(gravity_work(sphere(1),halo,1))
        self.assertAlmostEqual(a.gravity/G,2.)
        self.assertAlmostEqual(a.correction/G,(3*3-4*2)/8)
        with self.assertRaises(ValueError):
            list(gravity_work(sphere(1),halo,3))
        with self.assertRaises(ValueError):
            list(gravity_work(sphere(1),dict(halo,r_tab=[1.]),1))

    def test_donor(self):
        u=[0.,2.,5.]
        self.assertEqual(kinetic_flux(u,0,0.),0.)
        self.assertEqual(kinetic_flux(u,1,8.),4.)
        self.assertEqual(kinetic_flux(u,1,-8.),-9.)

    def test_unequal_clipped_intervals(self):
        data=[dict(time=t,rho=t+1) for t in (0,1,3,6,10)]
        parts=list(weights(data,3,6))
        self.assertEqual(integrate(data,parts,[x["time"] for x in data]),(10.5,0.,0.))
        work,left,right=integrate(data,parts,[x["time"]**2 for x in data])
        # Integrate t² from t=2 to 5 independently of the interpolation.
        self.assertAlmostEqual(work+left,39.)
        self.assertAlmostEqual(work+right,39.)
        self.assertGreater(work,39.)
        with self.assertRaises(ValueError):
            list(weights(data,1,5))


if __name__=="__main__":
    unittest.main()
