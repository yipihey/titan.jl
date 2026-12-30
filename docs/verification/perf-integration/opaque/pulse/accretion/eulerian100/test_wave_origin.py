import math
import unittest

from wave_origin import reach


class AcousticReach(unittest.TestCase):
    def test_cross_multiple_shells(self):
        grid = [0., 1., 3., 7.]
        speeds = [[2., 4., 1.]]*3
        self.assertEqual(reach(grid, [0., 1., 1.5], speeds, 2), 3.5)
        self.assertEqual(reach(grid, [0., 1.], speeds, 1), 3.)

    def test_linear_time_dependence(self):
        grid = [0., 10.]
        times = [0., .5, 2.]
        speeds = [[1.], [2.], [5.]]
        self.assertEqual(reach(grid, times, speeds, 2), 6.)
        self.assertEqual(reach(grid, times, speeds, 2, 0.), 3.5)
        self.assertEqual(reach(grid, times, speeds, 2, 1.), 8.5)

    def test_unresolved_path(self):
        for speed in (0., -1., math.nan, 2.):
            with self.assertRaises(ValueError):
                reach([0., 1.], [0., 1.], [[speed]]*2, 1)
