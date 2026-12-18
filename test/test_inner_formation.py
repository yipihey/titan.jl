"""Verify the geometric bias of a fixed number of faces in smooth infall."""
import unittest

from check_cloud_surface import surface_criteria


class SmoothInfall(unittest.TestCase):
    def test_homologous(self):
        # Sound speed is constant and v = -r. The sonic radius is 1
        # on both grids. The same velocity span involves twice as many
        # faces when every interval is bisected.
        def scan(n,reach):
            def face(i):
                return dict(u_cm_s=-i/n,cs_inner=1.,cs_outer=1.,rho=0.002,xH2=0.)
            return surface_criteria(face,2*n,reach=reach)
        self.assertEqual(scan(6,6)["shock"],6)
        self.assertEqual(scan(12,6)["shock"],0)
        self.assertEqual(scan(12,12)["shock"],12)
        self.assertEqual(scan(12,12)["sonic"],12)

    def test_first_sonic_face(self):
        speeds = [0.,0.1,0.7,1.,0.7,1.2]
        def face(i):
            return dict(u_cm_s=-speeds[i],cs_inner=1.,cs_outer=1.,rho=0.002,xH2=0.)
        self.assertEqual(surface_criteria(face,6,reach=1)["sonic"],0)
        self.assertEqual(surface_criteria(face,6,reach=2)["sonic"],3)
        self.assertEqual(surface_criteria(face,6)["sonic"],3)
        with self.assertRaises(ValueError):
            surface_criteria(face,6,reach=0)


if __name__=="__main__":
    unittest.main()
