import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from audit_inner_density import crossing


class Crossings(unittest.TestCase):
    def test_hydrogen_density_first_upward(self):
        rows = [dict(logn_c=x) for x in (3.0, 3.1, 3.2, 3.05, 3.3)]
        self.assertEqual(crossing(rows, 3.0), 2)
        self.assertEqual(crossing(rows, 3.1), 4)
        for level in (2.5, 3.2):
            with self.assertRaises(ValueError):
                crossing(rows, level)
        rows[1]["logn_c"] = "nan"
        with self.assertRaises(ValueError):
            crossing(rows, 3.0)


if __name__ == "__main__":
    unittest.main()
