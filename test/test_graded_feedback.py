"""Compare held-field residuals with independent stage and shell records."""
import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from central_h2_budget import C2, GAMMA

DATA = ROOT / "docs/verification/graded-start/dissociation/core"


def records(grid, name):
    with (DATA / grid / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def key(r):
    return tuple(int(r[s]) for s in ("step", "bins", "bin", "k"))


class Feedback(unittest.TestCase):
    def test_closure(self):
        for grid, count, failures in (("coarse", 1, 9), ("fine", 2, 10)):
            data = records(grid, "feedback")
            self.assertEqual(len(data), 42 * count)
            bad = set()
            for r in data:
                self.assertEqual(r["thermal"], "true")
                peak, tol = float(r["peak"]), float(r["tol"])
                self.assertEqual(tol, 1e-6)
                self.assertEqual(r["closed"] == "true", peak <= tol)
                gas, rad, scale = map(float, (r["gas_erg"], r["continuum_erg"], r["scale"]))
                self.assertLessEqual(abs(gas)/scale, peak)
                self.assertLess(abs(gas+rad)/scale, 2e-15)
                if peak > tol:
                    self.assertEqual(r["name"], "adjusted")
                    self.assertEqual(r["outcome"], "corrected")
                    bad.add((*key(r)[:3], r["theta"]))
                elif r["name"] == "adjusted":
                    self.assertEqual(r["outcome"], "already_closed")
            self.assertEqual(len(bad), failures)
            for species, bound in (("Hp", 0.2), ("Dp", 6)):
                self.assertGreater(max(abs(float(r[species])) for r in data
                                       if r["name"] == "original"), bound)

    def test_trajectory(self):
        for grid in ("coarse", "fine"):
            front = {key(r): r for r in records(grid, "front")}
            joint = {key(r): r for r in records(grid, "joint")
                     if int(r["bits"]) == 256 and float(r["scale"]) == 1}
            data = records(grid, "feedback")
            rows = {(key(r), float(r["theta"]), r["name"]): r for r in data}
            self.assertEqual(len(rows), len(data))
            for idx, pair in joint.items():
                for theta, weight in ((0.5, GAMMA), (1, C2)):
                    for name in ("original", "adjusted", "radiation"):
                        r = rows[idx, theta, name]
                        self.assertEqual(float(r["h"]), weight * float(front[idx]["dt"]))
                        if theta == 1:
                            h2, hd = ((front[idx]["final_x"], pair["saved_HD"])
                                      if name == "original" else (pair["H2"], pair["HD"]))
                            self.assertEqual((float(r["xH2"]), float(r["xHD"])),
                                             (float(h2), float(hd)))


if __name__ == "__main__":
    unittest.main()
