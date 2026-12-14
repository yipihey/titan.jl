from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_surface_episodes import episodes


class SurfaceEpisodes(unittest.TestCase):
    def setUp(self):
        self.rows = [dict(step=100+i, dt_s=i, core=i%2, edge=edge, M_surface=i/4)
                     for i, edge in enumerate([2,0,7,9,0,5,0,3])]

    def test_open_ends_and_single_sample(self):
        left, pair, one, right = episodes(self.rows)
        self.assertIsNone(left["bracket_s"])
        self.assertIsNone(right["bracket_s"])
        self.assertEqual(pair, dict(first=102, last=103, samples=2, span_s=3, bracket_s=9,
                                    empty_core=1, min_mass_sun=0.5, max_mass_sun=0.75))
        self.assertEqual((one["span_s"],one["bracket_s"]), (0,11))
        self.assertEqual(list(episodes(self.rows[1:2])), [])

    def test_bad_history(self):
        with self.assertRaises(ValueError):
            list(episodes(self.rows[::2]))
        self.rows[-1]["dt_s"] = "nan"
        with self.assertRaises(ValueError):
            list(episodes(self.rows))


if __name__ == "__main__":
    unittest.main()
