from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_heat import L_SUN, M_SUN, powers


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

    def test_inconsistent_profile(self):
        self.assertRaises(ValueError,powers,self.frame,self.state,3)
        self.frame["logrho"][0] = 1
        self.assertRaises(ValueError,powers,self.frame,self.state,2)


if __name__ == "__main__":
    unittest.main()
