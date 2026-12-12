"""Run with python3 -B test/test_cloud_chemistry.py."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from lw_budget import band, contribution
from cloud_chemistry import CHANNELS, M_H, forward, measure, rate


class CloudChemistryTest(unittest.TestCase):
    def test_band(self):
        group, coeff = band([0.7551,11.2,13.58993546844375,24.5873888,54.417765])
        self.assertEqual(group,3)
        self.assertEqual(round(coeff,2),5697.04)  # cgs, rounded to two decimals
        self.assertEqual(band([10.,12.4,20.])[0],2)
        for edges in ([],[3.,7.],[14.,19.],[11.,10.,16.],[11.,math.inf]):
            self.assertRaises(ValueError,band,edges)

    def test_colliders(self):
        # At 10,000 K the two hydrogen contributions are equal for
        # eight H2 molecules per neutral atom.
        terms = forward(10000., 1.e10, 8.e10, 1.e9)
        self.assertAlmostEqual(terms["forward_H"]/0.0055, 1.)
        self.assertAlmostEqual(terms["forward_H2"]/0.0055, 1.)
        self.assertAlmostEqual(terms["forward_He"]/0.0001733201637741611, 1.)
        self.assertAlmostEqual((terms["abn_forward"]-terms["forward_He"])/0.00078, 1.)
        self.assertEqual(forward(300., 1., 0., 0.)["abn_forward"], 1.14e-31*300**-0.38)
        self.assertRaises(ValueError, forward, 0., 1., 1., 1.)
        self.assertRaises(ValueError, forward, 300., -1., 1., 1.)

    def test_encoding(self):
        f = {"frac_h2_rate_hm": [-0.5], "exp2_h2_rate_hm": [-400.]}
        self.assertEqual(rate(f,"hm",0), -2.**-401)
        for bad in (float("nan"), 0.3, -1200.):
            f["exp2_h2_rate_hm"] = [bad]
            self.assertRaises(ValueError, rate, f, "hm", 0)

    def test_molecules_and_signed_sources(self):
        # Eight hydrogen nuclei, four bound in two molecules.
        rho = 8*M_H
        state = {"rho":[rho], "T":[100.]}
        frame = {"logrho":[math.log10(rho)], "logT":[2.]}
        for i,key in enumerate(("xHp","xH2","xHep","xHepp","xDp","xHD"), 1):
            frame[key] = state[f"x_chem_{i}"] = [0.5 if key == "xH2" else 0.]
        for i in range(1,5):
            state[f"Y_nuc_{i}"] = [float(i == 1)]
        for key,x in zip((*CHANNELS,"net"),(1.,0.,2.,0.,-4.,0.,-1.),strict=True):
            m,e = math.frexp(x)
            frame["frac_h2_rate_"+key] = [m]
            frame["exp2_h2_rate_"+key] = [float(e)]
        step = dict(step=3,t_s=7.,dt_s=1.)
        self.assertEqual(contribution(frame,0),4/7)
        self.assertIsNone(contribution({k:[0.] for k in frame},0))
        row = measure(frame,step,state,0)
        self.assertEqual(row["dt_over_chem"],0.5)
        self.assertEqual(row["net"],-1.)
        self.assertEqual(row["channel_error"],0.)
        self.assertAlmostEqual(row["forward_H"]/3.52e-29,1.)
        frame["xH2"] = [0.25]
        self.assertRaises(ValueError,measure,frame,step,state,0)


if __name__ == "__main__":
    unittest.main()
