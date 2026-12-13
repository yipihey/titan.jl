"""Frequency and shell controls for the fixed-field H recombination probes."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_rydberg import A_RAD, integrate, occupation, planck_share, shells, vf96


class RydbergChecks(unittest.TestCase):
    def test_bounds(self):
        self.assertIsNone(vf96(2.43))
        self.assertIsNone(vf96(1.1e9))
        self.assertEqual(planck_share(54.5),1.)
        self.assertLess(planck_share(700.),1.)
        self.assertEqual(occupation(1.e3),0.)
        self.assertAlmostEqual(occupation(1.e-10)*1.e-10,1.,places=9)
        for n in (0,10,40):
            grid = shells(n)
            self.assertAlmostEqual(math.fsum(w for _,w in grid),484)
            self.assertTrue(all(16.5<k<500.5 for k,_ in grid))

    def test_identical_spectra(self):
        equal = integrate(54.5,A_RAD*54.5**4,1.e3,0.,10,128)
        self.assertTrue(math.isclose(equal["gas"],equal["bath"],rel_tol=1.e-14))
        self.assertTrue(0 < equal["high_n"] < equal["gas"])
        with self.assertRaises(ValueError):
            integrate(54.5,A_RAD*54.5**4,1.e3,0.,10,127)

    def test_same_band_energy(self):
        # The group normalizations must conserve identical energy even
        # when its high-frequency edge cuts through the Planck spectrum.
        for temp in (3.,54.5,750.):
            energy = A_RAD*54.5**4
            halves = integrate(temp,energy,1.e3,0.,10,256)
            fine = integrate(temp,energy,1.e3,0.,10,512,limit=56)
            self.assertTrue(math.isclose(halves["gas_scale"]*A_RAD*temp**4*planck_share(temp),
                                         energy,rel_tol=1.e-14))
            # Require convergence well inside 0.1% for the reported rates.
            for k in ("gas","bath","sp"):
                self.assertTrue(math.isclose(halves[k],fine[k],rel_tol=1.e-5), (temp,k))


if __name__=="__main__":
    unittest.main()
