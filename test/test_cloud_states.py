from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_cloud_states import differences


class CloudStates(unittest.TestCase):
    def test_signed_flux_and_tied_maximum(self):
        d = differences(1., "F_3", [10., -1., 1.], [9., 2., -2.])
        self.assertEqual(d["max_abs_index"], 2)
        self.assertEqual(d["reference_at_change"], -1.)
        self.assertEqual(d["trial_at_change"], 2.)
        self.assertEqual(d["relative_sup"], .3)
        self.assertEqual(d["trial_max_abs"], 9.)

    def test_zero_and_unchanged(self):
        d = differences(1., "E_1", [0.], [1.])
        self.assertIsNone(d["relative_sup"])
        self.assertEqual(d["max_abs_index"], 1)
        d = differences(1., "rho", [1.], [1.])
        self.assertEqual(d["max_fractional"], 0.)
        for key in ("max_abs_index", "reference_at_change", "trial_at_change"):
            self.assertIsNone(d[key])


if __name__ == "__main__":
    unittest.main()
