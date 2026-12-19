"""Independent uniform sphere and corrupted halo records."""
import math
import json
import tempfile
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from abn02_initial import check_halo, interpolate, support_join, PC_CM, M_SUN, G, GEV_G


class CloudInitial(unittest.TestCase):
    def test_match_face(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            def join(*args):
                (root/"provenance.json").write_text(json.dumps(dict(args=["run","z19",*args])))
                return support_join(root,[0.,M_SUN,3*M_SUN,5*M_SUN])

            self.assertEqual(join(),0)
            self.assertEqual(join("--support-msun=1"),1)
            self.assertEqual(join("--support-msun","2"),2)
            for m in ("0","-1","nan","inf","4"):
                with self.assertRaises(ValueError):
                    join("--support-msun",m)

    def test_uniform_sphere(self):
        radii = [0.1*PC_CM,PC_CM,10*PC_CM]
        data = [(-1,0),(0,0),(1,0)]
        h = dict(r_tab=radii,rho_tab=[GEV_G]*3,alpha=[0.,0.],
                 m_tab=[4*math.pi/3*r**3*GEV_G for r in radii],
                 phi_tab=[-2*math.pi*G*GEV_G*(radii[-1]**2-r**2/3) for r in radii])
        check_halo(h,data)
        for key in h:
            wrong = {k:v.copy() for k,v in h.items()}
            wrong[key][1] = 1.
            with self.subTest(key=key),self.assertRaises(ValueError):
                check_halo(wrong,data)

    def test_inner_extension_and_sign(self):
        v = [(-1,-2),(1,4)]
        self.assertEqual(interpolate(v,-2),-2)
        self.assertEqual(interpolate(v,0),1)
        self.assertEqual(interpolate(v,1),4)
        with self.assertRaises(ValueError):
            interpolate(v,2)


if __name__=="__main__":
    unittest.main()
