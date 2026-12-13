from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_central_h2 import first_face, terms


class CentralH2(unittest.TestCase):
    def test_reconstruction_on_unequal_shells(self):
        r = [0., 1., 3., 7.]
        # Cell centres 0.5, 2 and 5. Both signs of a linear gradient.
        for slope in (-1., 1.):
            q = [10 + slope*v for v in (.5, 2., 5.)]
            self.assertEqual(first_face(q,r,-1),10+slope)
            self.assertEqual(first_face(q,r,1),q[0])
        self.assertEqual(first_face([1,2,1],r,-1),2)
        self.assertEqual(first_face([1,1,1],r,-1),1)
        # Gradients 2 and 1 give the harmonic slope 4/3.
        self.assertAlmostEqual(first_face([0,3,6],r,-1),3-4/3)

    def test_mass_change_and_signed_sources(self):
        volume = 4*math.pi/3
        state = dict(r=[0,1,2,3],u=[0,-1,0,0],rho=[1,1,1],T=[1,1,1],
                     x_chem_2=[.25,.5,.5])
        row = dict(r_outer_cm=1,rho=1,T_K=1,dm_g=volume,
                   h2_tracer_g_s=-volume,mix_dxH2_s=1,chemical_dxH2_s=-1.5)
        # Inflow at 3 shell masses/s, carrying 0.25 more than the cell.
        self.assertAlmostEqual(terms(state,row)["total_s"],.25)
        state["x_chem_2"] = [.25]*3
        self.assertEqual(terms(state,row)["advection_s"],0)
        for field in ("r_outer_cm","rho","dm_g","T_K","h2_tracer_g_s"):
            with self.subTest(field=field), self.assertRaises(ValueError):
                terms(state,dict(row,**{field:0}))


if __name__ == "__main__":
    unittest.main()
