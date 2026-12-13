"""Separate repeated unbalanced states from equilibrium and redistribution."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_stall import intervals


class Stall(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        (self.root / "solver.csv").write_text(
            "step,dt_s,error_estimate\n" + "".join(f"{i},1,0\n" for i in range(1, 8)))
        (self.root / "conservation.csv").write_text(
            "step,dE_tot,imbalance,h2_escaped_erg\n"
            "1,0,0,0\n2,0,2,1\n3,0,3,1\n4,0,2,1\n5,1,1,0\n6,0,-1,3\n7,0,nan,0\n")

    def test_intervals(self):
        calls = []
        def unchanged(root, step):
            calls.append(step)
            return step != 4
        a, b = intervals(self.root, 6, unchanged)
        self.assertEqual(calls, [2, 3, 4, 6])
        self.assertEqual((a["first"], a["last"], a["imbalance_erg"]), (2, 3, 5))
        self.assertEqual((b["accepted"], b["h2_escaped_erg"]), (1, 3))

    def test_nonfinite(self):
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            list(intervals(self.root, 7, lambda *_: True))


if __name__ == "__main__":
    unittest.main()
