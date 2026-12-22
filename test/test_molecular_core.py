import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from audit_molecular_core import loss_metrics


class ShellLoss(unittest.TestCase):
    def test_signed_budget_positive_shares(self):
        r = loss_metrics([2, -4, 1], [1, 1, 6], 4)
        self.assertEqual((r["gas_loss"], r["positive"], r["relative_gap"]), (4, 8, 0))
        self.assertEqual((r["peak_shell"], r["peak_share"]), (3, 0.75))

    def test_no_cooling_and_missing_samples(self):
        self.assertIsNone(loss_metrics([-1], [1], -1)["peak_share"])
        self.assertIsNone(loss_metrics([0], [1], 0)["relative_gap"])
        with self.assertRaises(ValueError):
            loss_metrics([float("nan")], [1], 0)
        with self.assertRaises(ValueError):
            loss_metrics([2], [1, 2], 2)


if __name__ == "__main__":
    unittest.main()
