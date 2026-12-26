"""Check retry accounting against a history with known wall and physical times."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from audit_step_cost import read, summarize


class StepCost(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "perf.csv"
        self.header = "step,dt_s,wall_s,newton_iters,rej_newton,rej_err\n"

    def test_committed_prefix_and_groups(self):
        self.path.write_text(self.header + "1,2,1,7,0,0\n2,1,2,9,2,0\n"
                             "3,1,3,6,0,1\n4,4,4,8,1,1\n5,")
        rows = list(read(self.path, 4))
        summary = {r["group"]: r for r in summarize(rows, 1, 4)}
        self.assertEqual(summary["all"]["newton_rejects"], 3)
        self.assertEqual(summary["all"]["error_rejects"], 2)
        self.assertEqual(summary["all"]["accepted_iters_median"], 7.5)
        self.assertEqual(summary["nonlinear"]["wall_share"], 0.2)
        self.assertEqual(summary["nonlinear"]["advance_share"], 0.125)
        self.assertEqual(summary["both"]["steps"], 1)
        self.assertEqual(sum(r["steps"] for g, r in summary.items() if g != "all"), 4)
        self.assertEqual(next(summarize(rows, 2, 3))["wall_s"], 5)
        with self.assertRaises(ValueError):
            list(read(self.path, 5))

    def test_invalid_prefix(self):
        for bad in ("", "2,1,1,2,0,0", "1,1,nan,1,0,0", "1,0,1,1,0,0",
                    "1,1,1,1,-1,0", "1,1,1,1,0,0\n1,1,1,1,0,0"):
            self.path.write_text(self.header + bad)
            with self.assertRaises(ValueError):
                list(read(self.path, 1 + bad.count("\n")))


if __name__ == "__main__":
    unittest.main()
