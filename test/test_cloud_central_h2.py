from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_central_h2 import first_face, profile_terms, terms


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

    def test_profile_faces_and_molecular_units(self):
        state = dict(r=[0,1,2,3], u=[0,0,0,0], rho=[1,3,3],
                     x_chem_2=[.25,.5,.5])
        # Face D=2, mean density=2, spacing=1, d(x)=1/4 and A/V=3.
        # Six lost molecules / four H nuclei give dx/dt=-3.
        rates = profile_terms(state,1.,-6.,4.)
        self.assertEqual(rates["mixing_s"],3.)
        self.assertEqual(rates["chemistry_s"],-3.)
        self.assertEqual(rates["total_s"],0.)
        self.assertGreater(rates["profile_error_s"],0)
        # Loss of a tiny abundance gradient in Float32 would erase mixing.
        state["x_chem_2"][1] = math.nextafter(.25,0.)
        self.assertLess(profile_terms(state,1.,0.,4.)["mixing_s"],0.)
        for d,n in ((-1,4),(math.nan,4),(1,0),(1,math.inf)):
            with self.assertRaises(ValueError):
                profile_terms(state,d,-6.,n)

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
