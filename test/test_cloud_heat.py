from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_heat import L_SUN, M_SUN, powers
from cloud_curvature import GAMMA, curvature, indicators
from check_cloud_convection import check_step, tracer_balance


class CloudHeat(unittest.TestCase):
    def setUp(self):
        # Volumes V and 7V, shell masses V and 14V. A negative convective
        # luminosity at the shared face heats the inner shell alone.
        self.v = v = 4*math.pi/3
        self.state = dict(r=[0,1,2],rho=[1,2])
        self.frame = dict(logrho=[0,math.log10(2)],cv_heat=[14,-1],
                          L_conv=[-7*v/L_SUN,-7*v/L_SUN],
                          h2_line_net=[2,1],h2_L=[2*v/L_SUN,9*v/L_SUN])

    def test_redistribution(self):
        inner = powers(self.frame,self.state,1)
        self.assertAlmostEqual(inner["conv_over_h2"],7)
        self.assertAlmostEqual(inner["conv_out_erg_s"],-14*self.v)
        full = powers(self.frame,self.state,2)
        self.assertAlmostEqual(full["mass_solar"]*M_SUN,15*self.v)
        self.assertAlmostEqual(full["net_conv_erg_s"],0.)
        self.assertAlmostEqual(full["heating_erg_s"],14*self.v)
        self.assertAlmostEqual(full["h2_loss_erg_s"],9*self.v)
        self.assertAlmostEqual(full["h2_gap_erg_s"],0.)
        self.assertAlmostEqual(full["conv_gap_erg_s"],0.)

    def test_nonzero_surface_and_absent_loss(self):
        self.frame.update(cv_heat=[14,-2], L_conv=[-7*self.v/L_SUN,0],
                          h2_line_net=[0,0], h2_L=[0,0])
        full = powers(self.frame,self.state,2)
        self.assertAlmostEqual(full["conv_out_erg_s"],14*self.v)
        self.assertAlmostEqual(full["conv_gap_erg_s"],0.)
        self.assertIsNone(full["conv_over_h2"])

    def test_signed_convection_integral(self):
        # Unit radius and a linearly increasing inward power. The interval
        # mean is zero even though its endpoint power is positive.
        weight = 1/math.sqrt(2)
        def row(a,b):
            return dict(from_s=1.,time_s=3.,dt_used=2.,
                        tr_flux=-a,end_flux=-b,tr_power=4*math.pi*a,end_power=4*math.pi*b,
                        convective_heat_erg=2*(weight*(4*math.pi*a)+(1-weight)*(4*math.pi*b)))
        values = row(1-math.sqrt(2),1.)
        self.assertAlmostEqual(check_step(values,1.),0.)
        self.assertEqual(check_step(row(1.,1.),1.),8*math.pi)
        for key in ("time_s","end_power","tr_flux","convective_heat_erg"):
            self.assertRaises(ValueError,check_step,{**values,key:123.},1.)

    def test_tracer_mass_and_fraction(self):
        # In one second 2 g enter carrying x=1/2 into 2 g with x=1/4.
        # Mixing supplies 1/2 g of tracer and chemistry removes 1/4 g.
        row = dict(initial_g=2, final_g=4, initial_x=.25, final_x=.4375, dt_used=1)
        for stage in ("tr","end"):
            row.update({stage+"_in_g_s":2, stage+"_face_x":.5,
                        stage+"_mix_g_s":.5, stage+"_chem_g_s":-.25})
        a = tracer_balance([row])
        self.assertEqual(a["advection_x"],.125)
        self.assertEqual(a["mixing_x"],.125)
        self.assertEqual(a["chemistry_x"],-.0625)
        self.assertEqual(a["closure_x"],0)
        halves = [dict(row,dt_used=.5,final_g=3,final_x=.375),
                  dict(row,dt_used=.5,initial_g=3,initial_x=.375)]
        self.assertEqual(tracer_balance(halves),a)
        self.assertRaises(ValueError,tracer_balance,[row,row])
        self.assertRaises(ValueError,tracer_balance,[dict(row,end_chem_g_s=math.nan)])
        bad = tracer_balance([dict(row,final_g=5)])
        self.assertEqual(bad["mass_gap_g"],1)
        self.assertEqual(bad["tracer_gap_g"],.4375)
        self.assertEqual(bad["closure_x"],.1875/5)

    def test_curvature(self):
        # Log-linear evolution has equal slopes. For log y = t² the
        # slopes on [0,γ] and [γ,1] differ by one.
        tol = 0.005
        self.assertAlmostEqual(curvature((1,math.exp(GAMMA),math.e),tol),0)
        self.assertAlmostEqual(curvature((1,math.exp(GAMMA**2),math.e),tol),
                               (1-GAMMA)/(3*tol))
        row = dict(initial_x=0,stage_x=0,final_x=.01,initial_rho=1,stage_rho=1,
                   final_rho=1,initial_T=5,stage_T=5,final_T=5)
        def measure(values, radius=.25):
            return indicators(values,(1,5,0),radius,tol)
        self.assertIsNone(measure(row)["e_log_xH2"])
        self.assertAlmostEqual(measure(row)["e_xH2"],math.log(1.2)/(3*tol))
        self.assertRaises(ValueError,measure,row,1)
        for key,value in (("initial_T",4),("stage_x",-.01),("stage_rho",math.nan)):
            self.assertRaises(ValueError,measure,dict(row,**{key:value}))

    def test_inconsistent_profile(self):
        self.assertRaises(ValueError,powers,self.frame,self.state,3)
        self.frame["logrho"][0] = 1
        self.assertRaises(ValueError,powers,self.frame,self.state,2)


if __name__ == "__main__":
    unittest.main()
