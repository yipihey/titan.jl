import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from refinement_mass import centre_sample, mass_change


class CentralSample(unittest.TestCase):
    def test_connected_wave_excludes_origin_and_detached_outflow(self):
        state = dict(T=[7.,8.,6.],u=[-1.e-27,2.,0.,8.])
        self.assertEqual(centre_sample(state),dict(origin_u_cm_s=-1.e-27,
            first_face_u_cm_s=2.,connected_outward=1,centre_minus_next_K=-1.,
            third_minus_second_K=-2.))
        state["u"][2] = float("nan")
        with self.assertRaises(ValueError):
            centre_sample(state)
from compare_cloud_states import shell_volume


class ShellIncrements(unittest.TestCase):
    def test_tiny_change_with_large_static_envelope(self):
        a = 1.
        b = math.nextafter(a, 0.)
        m = mass_change([0.,1.,1e8],[a,1.],[b,1.])
        self.assertEqual(m["delta_g"],shell_volume(0.,1.)*(b-a))
        self.assertEqual(m["gross_g"],-m["delta_g"])
        self.assertGreater(m["spacing_g"],m["gross_g"])

    def test_internal_redistribution(self):
        # Radii 1 and 2 give a volume ratio of 1 to 7.
        m = mass_change([0.,1.,2.],[1.,2.],[8.,1.])
        self.assertLessEqual(abs(m["delta_g"]),math.ulp(m["gross_g"]))
        self.assertAlmostEqual(m["gross_g"],14*shell_volume(0.,1.))

    def test_invalid_profiles(self):
        for radii, rho in (([1.,2.],[1.]),([0.,0.],[1.]),([0.,1.],[math.nan]),
                           ([0.,1.,2.],[1.]),([0.,1.],[-1.])):
            with self.assertRaises(ValueError):
                mass_change(radii,rho,rho)


if __name__ == "__main__":
    unittest.main()
