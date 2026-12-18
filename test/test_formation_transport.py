"""Independent translating-frame and resolution checks."""
from math import pi
import unittest

from check_formation_transport import boundary, derivative, ledger, locate, mass_speed, match


def uniform(rho,u,p):
    return dict(rho=rho,velocity=u,p=p,stress=0.,area=1.,flux=rho*u,cs_inner=1.)


class MovingFrame(unittest.TestCase):
    def test_translating_jump(self):
        # A planar pair with outward pattern speed 1. The jump in dynamic
        # pressure from the compressed side to the dilute side is 12.
        a,b=uniform(4,0,13),uniform(1,-3,1)
        self.assertEqual(mass_speed(a,b),1)
        self.assertIsNone(mass_speed(b,b))
        for boost in (-5,0,17):
            c,d=uniform(4,boost,13),uniform(1,boost-3,1)
            s=mass_speed(c,d)
            self.assertEqual(s,1+boost)
            for side in c,d:
                x=boundary(side,s)
                self.assertEqual((x["j"],x["pi"],x["flux"],x["thrust"]),(-4,17,-4,17))
        # Mistaking the lab frame for the translating one loses mass balance.
        self.assertNotEqual(boundary(a,0)["j"],boundary(b,0)["j"])

    def test_static_sphere_swept_outward(self):
        # At rest with uniform pressure, a band translated outwards gains
        # gas solely because its outer area is larger. Integrated pressure
        # flux is cancelled by the spherical geometry term.
        cells={}
        for i in (1,2):
            cells[i]=dict(uniform(2,0,5),radius_cm=i,dual_g=3,
                          u_cm_s=0.,dual_g_s=0.,momentum_per_mass=0.,
                          gravity=0.,radiation=0.,lever=0.)
            cells[i]["area"]=4*pi*(i-0.5)**2
        x=ledger([cells]*3,1,2,3.,1.,2.)
        delta=8*pi
        self.assertAlmostEqual(x["mass_storage"],6*delta)
        self.assertAlmostEqual(x["momentum_storage"],-18*delta)
        self.assertAlmostEqual(x["geometry"],5*delta)
        self.assertEqual(x["mass_fd_gap"],0.)
        self.assertEqual(x["momentum_fd_gap"],0.)
        static=ledger([cells]*3,1,2,0.,1.,2.)
        self.assertEqual(static["mass_fd_gap"],0.)
        self.assertEqual(static["momentum_storage"],0.)
        changed={**cells,1:dict(cells[1],dual_g=4.)}
        with self.assertRaises(ValueError):
            ledger([cells,cells,changed],1,2,0.,1.,2.)

    def test_smooth_sonic_point(self):
        def cell(r):
            return dict(radius_cm=r,rc=r,u_cm_s=-r,cs_inner=1.,cs_outer=1.,heat=0.)
        x=locate({1:cell(0.5),2:cell(2.)},2)
        self.assertEqual(x["linear"],1.)
        self.assertEqual(x["deficit"],1.)
        self.assertIsNone(x["heating"])
        with self.assertRaises(ValueError):
            locate({1:cell(1.5),2:cell(2.)},2)
        # Nonuniform samples of x(t) = 2t² + 3t + 4 at -2, 0, 3.
        self.assertEqual(derivative(6,4,31,2,3),3.)

    def test_no_extrapolation(self):
        with self.assertRaises(ValueError):
            list(match([dict(rho_mean=1.),dict(rho_mean=2.)],3.))


if __name__=="__main__":
    unittest.main()
