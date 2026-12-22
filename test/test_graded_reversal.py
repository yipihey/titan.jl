"""Check clock matching and density continuity in a two-interval replay."""
import csv
from math import fsum, isclose
from pathlib import Path
import sys
import unittest


ARCHIVE = Path(__file__).resolve().parents[1] / "docs/verification/collapse-clock/formation/reversal"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def clock(row, key):
    return float(row[key + "_s"]), float(row[key + "_lo_s"])


class Reversal(unittest.TestCase):
    def test_two_intervals(self):
        records = read(ARCHIVE / "steps.csv")
        self.assertEqual(len(records), 14)
        initial = records[0]
        for n in (1, 2, 4):
            start = clock(initial, "from")
            rho = float(initial["start_rho"])
            density = [rho]
            for k in (835, 836):
                rows = [r for r in records if int(r["bins"]) == n and int(r["step"]) == k]
                self.assertEqual([int(r["bin"]) for r in rows], list(range(1, n + 1)))
                ref = next(r for r in records if int(r["step"]) == k and int(r["bins"]) == 1)
                for r in rows:
                    self.assertEqual(r["mode"], "trbdf2")
                    self.assertEqual(start, clock(r, "from"))
                    self.assertEqual(rho, float(r["start_rho"]))
                    end = clock(r, "time")
                    self.assertEqual(end, clock(r, "target"))
                    duration = fsum((*end, -start[0], -start[1]))
                    self.assertEqual(duration, float(r["dt_used"]))
                    self.assertTrue(isclose(duration, float(ref["dt_used"]) / n, rel_tol=1e-14))
                    start, rho = end, float(r["rho"])
                self.assertEqual(start, clock(ref, "time"))
                density.append(rho)
            self.assertLess(density[1], min(density[0], density[2]))


if __name__ == "__main__":
    if len(sys.argv) == 2 and not sys.argv[1].startswith("-"):
        ARCHIVE = Path(sys.argv.pop())
    unittest.main()
