"""Regression checks for the dissociation equilibrium and its units."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_h2_levels import KB, moments, standard
from cloud_dissociation import neutral_mode


class HydrogenLevels(unittest.TestCase):
    def test_standard_state_and_stoichiometry(self):
        # Unit Kp corresponds to the number density at one bar.
        row = dict(T=2000,G_kJ_mol=0,log10Kf=0)
        self.assertEqual(standard(row),1.e6/(KB*2000))
        # JANAF formation is for half of a molecule.
        row.update(G_kJ_mol=106.760,log10Kf=-2.788)
        self.assertAlmostEqual(math.log10(standard(row)*KB*2000/1.e6),-5.576,delta=0.001)
        with self.assertRaises(ValueError):
            standard(dict(row,log10Kf=2.788))

    def test_two_levels(self):
        t = 2000
        # At this spacing the two states have equal total probabilities.
        gap = math.log(3)*KB*t
        z,e,c = moments(t,[(0,1),(gap,3)])
        self.assertAlmostEqual(z,2)
        self.assertAlmostEqual(e/gap,0.5)
        self.assertAlmostEqual(c,math.log(3)**2/4)

    def test_density_competes_with_dissociation(self):
        def fraction(pool,K):
            slope,h2 = neutral_mode(2000,pool/2,pool/4,0,K)
            self.assertLess(slope,0)
            self.assertAlmostEqual((pool-2*h2)**2/(h2*K),1.)
            return 2*h2/pool
        self.assertAlmostEqual(fraction(2,2),0.5)
        self.assertAlmostEqual(fraction(200,200),0.5)
        self.assertGreater(fraction(6,4),0.5)
        self.assertLess(fraction(4,6),0.5)


if __name__=="__main__":
    unittest.main()
