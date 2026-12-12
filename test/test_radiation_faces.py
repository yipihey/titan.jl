import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from radiation_faces import C_LIGHT as c, screen


class RadiationFaces(unittest.TestCase):
    def test_distinguish_relative_and_absolute_peaks(self):
        row = screen([1., 1., 10., 8.], [999*c, -3*c, 18*c, 10*c, 999*c])
        self.assertEqual(row["interior_faces"], 3)
        self.assertEqual(row["above_both"], 2)
        self.assertEqual((row["max_ratio"], row["ratio_face"]), (3., 2))
        self.assertEqual((row["max_excess_erg_cm3"], row["excess_face"]), (8., 3))

    def test_empty_group(self):
        row = screen([0., 0.], [c, 0., -c])
        self.assertIsNone(row["excess_face"])
        self.assertIsNone(row["ratio_face"])
        self.assertEqual(screen([0., 0.], [0., c, 0.])["max_ratio"], math.inf)

    def test_invalid_input(self):
        for e, f in [([1.], [0., 0.]), ([1., 2.], [0., 0.]),
                     ([-1., 1.], [0., 0., 0.]), ([0., 1.], [0., math.nan, 0.])]:
            with self.assertRaises(ValueError):
                screen(e, f)


if __name__ == "__main__":
    unittest.main()
