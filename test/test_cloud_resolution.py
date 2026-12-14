import math
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_resolution import resolution, destruction
from force_window import G, TERMS


def shells(r=(0.,2.,3.),mach=(.25,.5),u=(0.,-2.,-2.)):
    state = dict(r=r,u=u,rho=[1.,4.])
    return list(resolution(9,SimpleNamespace(state=state,frame=dict(cv_mach=mach))))


class CloudResolution(unittest.TestCase):
    def test_connected_destruction(self):
        state = dict(r=[0.,1.,2.,3.],u=[0.,-1.,-1.,-2.],rho=[4.,3.,2.],
                     T=[2000.,1999.,1900.],m=[0.,2.,5.,9.],x_chem_2=[.9,.9,.95])
        f = dict(cv_mach=[.1,.2,.3],h2_line_net=[-1.,0.,2.],
                 exp2_h2_rate_net=[0.,0.,0.],**{"mom_"+k:[1.,2.] for k in TERMS})
        def check(net):
            f["frac_h2_rate_net"] = net
            row, = destruction(1,SimpleNamespace(state=state,frame=f,mass=[2.,3.,4.],
                                                 time=3.,time_lo=0.))
            return row
        row = check([-.5,0.,-.5])
        self.assertEqual((row["mass_g"],row["outer_cm"],row["pressure"]),(2.,1.,1.))
        self.assertEqual((row["min_zone"],row["peak_cooling_shell"]),(1,3))
        self.assertEqual(row["first_minus_second_K"],1.)
        self.assertEqual(check([-.5,-.5,.5])["pressure"],2.)
        self.assertIsNone(check([-.5]*3)["pressure"])
        empty = check([.5]*3)
        self.assertEqual(empty["mass_g"],0.)
        self.assertIsNone(empty["min_jeans_over_dr"])
        self.assertIsNone(empty["gravity"])

    def test_local_wavelength_and_nonuniform_grid(self):
        inner, outer = shells()
        self.assertEqual((inner["peak"],outer["peak"]),(0,1))
        self.assertEqual(inner["cs_cm_s"],4.)
        self.assertAlmostEqual(inner["jeans_cm"],4*math.sqrt(math.pi/G))
        self.assertEqual(inner["jeans_cm"],2*outer["jeans_cm"])
        self.assertEqual(inner["jeans_over_dr"],outer["jeans_over_dr"])

    def test_missing_speed_or_mach_and_invalid_grid(self):
        for rows in (shells(u=(0.,0.,1.)),shells(mach=(0.,.5)),shells(mach=(math.nan,.5))):
            self.assertIsNone(rows[0]["jeans_over_dr"])
            self.assertIsNotNone(rows[1]["jeans_over_dr"])
        for r in ((1.,2.,3.),(0.,2.,2.),(0.,2.)):
            with self.assertRaises(ValueError):
                shells(r=r)
