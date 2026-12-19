import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_face import A_RAD, G, SIGMA, split_face


class CloudFace(unittest.TestCase):
    def setUp(self):
        # Unit gravity, density and total pressure, alpha = 2.
        # hp = 1/2 and ell = 1. With delta = 4 this gives a² = 1.
        self.cell = dict(r_outer_cm=1, dm_g=1/G, rho=1, T_K=1, p_gas=1-A_RAD/3,
                         cp=6*SIGMA, delta=4, tau_blob=1, sup=1, loss=2, w=2,
                         F_conv=-12*SIGMA, conv_erg_g_s=48*math.pi*SIGMA*G)
        self.terms = dict(adv=1,diffusion=2,local_acc=-5)

    def measure(self, **kwargs):
        return split_face(dict(self.cell,**kwargs),self.cell,self.terms,2,0)

    def test_signed_balance(self):
        row = self.measure()
        self.assertAlmostEqual(row["drive_flux"],12*SIGMA)
        self.assertAlmostEqual(row["loss_flux"],-24*SIGMA)
        self.assertAlmostEqual(row["zero_flux_w"],1)
        self.assertAlmostEqual(row["delta_w_cm_s"],-1)
        self.assertAlmostEqual(row["drag"],-4)
        self.assertAlmostEqual(row["buoyancy"],-1)
        self.assertEqual(row["net_acc"],-2)
        for key in ("flux_gap_over_gross","heat_gap","local_gap","loss_gap"):
            self.assertAlmostEqual(row[key],0)

    def test_unavailable_zero_and_invalid_input(self):
        self.assertIsNone(self.measure(tau_blob=0)["zero_flux_w"])
        self.assertIsNone(self.measure(sup=-1)["delta_w_cm_s"])
        self.assertIsNone(self.measure(w=0,F_conv=0)["flux_gap_over_gross"])
        self.assertRaises(ValueError,self.measure,tau_blob=-1)
        self.assertRaises(ValueError,self.measure,w=math.nan)


if __name__=="__main__":
    unittest.main()
