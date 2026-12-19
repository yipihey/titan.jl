from math import pi
import unittest

from check_cloud_energy import f32
from check_optical_phase import events, gains, sample
from cloud_centre import L_SUN


class OpticalPhase(unittest.TestCase):
    def test_inward_flux(self):
        self.assertEqual(gains([0,-3,8,7]),[-3,11,-1])
        with self.assertRaises(ValueError):
            gains([1,2,3])

    def test_coincident_and_last_crossing(self):
        seq=[(1,3),(1,2),(2,5),(2,5),(2,4),(3,6)]
        rows=[dict(step=i,shock=j,L46=v) for i,(j,v) in enumerate(seq)]
        self.assertEqual([(e["step"],e["event"]) for e in events(rows)],
                         [(1,"minimum"),(2,"crossing"),(4,"minimum"),(5,"crossing")])

    def test_face_to_cell_mapping(self):
        r=list(range(66))
        lum=[0,-1,5]+[4]*63
        s=dict(r=r,F_2=[0]+[lum[k]*L_SUN/(4*pi*k*k) for k in r[1:]],
               T=[100]*65,rho=[1]*65)
        f=dict(L_2=[f32((x+y)/2) for x,y in zip(lum,lum[1:])],
               logT=[2]*65,logkap_2=[0]*65,xH2=[0.5]*65)
        result=sample(f,s,1)
        self.assertEqual(result["shell"],2)
        self.assertAlmostEqual(result["delta"],6.)
        self.assertAlmostEqual(result["following"],-1.)
        f["L_2"][1]=5.
        with self.assertRaisesRegex(ValueError,"shell luminosity"):
            sample(f,s,1)


if __name__=="__main__":
    unittest.main()
