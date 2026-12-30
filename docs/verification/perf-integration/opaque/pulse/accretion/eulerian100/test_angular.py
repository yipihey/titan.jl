import math
import unittest
from pathlib import Path

from angular import directions, weights
from compare import rows


class AngularTests(unittest.TestCase):
    def test_spherical_weights(self):
        for grid in ([0.,1.,2.,3.], [0.,1.e-8,1.,10.,1.e5]):
            for k in range(len(grid)-1):
                w = list(weights(grid,k))
                self.assertGreater(min(w),0)
                self.assertAlmostEqual(math.fsum(w),0.5,places=14)
                self.assertAlmostEqual(w[-1],(grid[k+1]**2-grid[k]**2)**1.5/
                                       (2*(grid[k+1]**3-grid[k]**3)),places=14)

    def test_triangular_storage(self):
        # Three impact rings visit shells (1,2,3), (2,3), (3).
        h = list(range(12)) + [0.25]*6 + [-0.25]*6
        self.assertEqual(list(directions(h,3,2,[1.,1.,1.],1.)),
                         [3.25,8.75,5.25,10.75,6.25,11.75])
        with self.assertRaises(ValueError):
            list(directions(h,3,0,[1.],-2.))

    def test_reconstructed_energy(self):
        data = list(rows(Path(__file__).parent/"precursor/angular.csv"))
        self.assertEqual([int(r["step"]) for r in data],list(range(7215,7244)))
        for r in data:
            energy = float(r["E"])
            self.assertAlmostEqual(float(r["angular"])/energy,1.,places=10)
            gap = float(r["dE"])-float(r["inward"])-float(r["outward"])
            self.assertAlmostEqual(gap/energy,0.,places=12)
