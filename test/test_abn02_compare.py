"""Independent epochs and plot-coordinate comparisons in ABN02 Figure 2."""
import csv
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from abn02_compare import THIRD, M_SUN, PC_CM, PARTICLE_G, interpolate, profiles, summarize
from abn02_third import vertices
from red_reversal import contrasts


class FigureTest(unittest.TestCase):
    def test_vector_page(self):
        import xml.etree.ElementTree as ET
        path = ET.Element("path",transform="matrix(1,2,3,-1,10,20)",d="M 1 2 L 3 4")
        self.assertEqual(list(vertices(path)),[(17.,20.),(25.,22.)])
        path.set("d","M 1 2 M 3 4")
        with self.assertRaisesRegex(ValueError,"connected"):
            list(vertices(path))
        with THIRD.open() as f:
            data = list(csv.DictReader(f))
        self.assertEqual(len(data),278)
        u = [(float(r["x"]),float(r["y"])) for r in data if r["curve"]=="vr_M"]
        self.assertEqual(u[-2:],[(4.29374,-1.64663),(4.29374,-1.69868)])

    def test_grid(self):
        snap = SimpleNamespace(config={"microphysics":{"x_primordial":0.75}},
             state=dict(r=[0.,2*PC_CM,4*PC_CM],m=[0.,2*M_SUN,18*M_SUN],
                        rho=[PARTICLE_G,2*PARTICLE_G],T=[100.,1000.],
                        x_chem_2=[0.1,0.2],u=[0.,-2e5,-4e5]))
        p = profiles(snap)
        self.assertEqual(p["vr_M"],([0.,1.],[-1.,-3.]))
        self.assertAlmostEqual(10**p["M_r"][0][0],2.)
        self.assertAlmostEqual(10**p["n_r"][0][0],4**(1/3))
        self.assertAlmostEqual(10**p["fH2_M"][1][0],0.075)
        self.assertEqual(contrasts(snap),dict(rho_excess=-0.5,T_excess=-0.9,x_chem_2_excess=-0.5))
        snap.state["m"][2] = snap.state["m"][1]
        with self.assertRaisesRegex(ValueError,"Non-increasing"):
            profiles(snap)

    def test_coverage(self):
        values = [interpolate([2.,4.],[1.,-3.],x) for x in range(1,6)]
        self.assertEqual(values,[None,1.,-1.,-3.,None])
        def row(x,d):
            return dict(step=1,time_s=1.,time_lo_s=1e-18,epoch="third",
                        nominal_yr=300000,offset_yr=-299999.,curve="vr_M",x=x,difference=d)
        s, = summarize([row(i,v) for i,v in enumerate(values,1)])
        self.assertEqual((s["covered"],s["vertices"],s["median"],s["median_abs"]),(3,5,-1.,1.))
        self.assertEqual((s["max_abs"],s["x_at_max"],s["unit"]),(3.,4,"km/s"))
        empty, = summarize([row(0,None)])
        self.assertEqual(empty["covered"],0)
        self.assertIsNone(empty["median_abs"])


if __name__=="__main__":
    unittest.main()
