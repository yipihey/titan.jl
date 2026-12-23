"""Compare held-field residuals with independent stage and shell records."""
import csv
from math import ulp
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from central_h2_budget import B, C2, GAMMA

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


class LocalBlock(unittest.TestCase):
    def test_coupled_budget(self):
        for grid, shells in (("coarse", 1), ("fine", 2)):
            data = records(grid, "block")
            self.assertEqual(len(data), 14 * shells * 6 * 2)
            joint = {key(r): r for r in records(grid, "joint")
                     if int(r["bits"]) == 256 and float(r["scale"]) == 1}
            rows = {(key(r), float(r["theta"]), int(r["j"]), float(r["scale"])): r
                    for r in data}
            self.assertEqual(len(rows), len(data))
            for (idx, theta, j, scale), r in rows.items():
                self.assertIn(idx, joint)
                self.assertEqual(r["closed"], "true")
                self.assertIn(r["outcome"], ("already_closed", "corrected"))
                self.assertLessEqual(abs(float(r["after"])), 1e-6)
                self.assertLess(abs(float(r["total"])), 2e-15)
                # Reconstruct the update with ordinary products instead of FMA.
                x, x0, m = map(float, (r["value"], r["saved"], r["mass"]))
                self.assertAlmostEqual(x, x0 + x0*float(r["delta"]), delta=ulp(x))
                required = (m*x - float(r["history_g"]) - float(r["transfer"]))/m
                self.assertAlmostEqual(required, float(r["required"]), delta=4*ulp(x))
                kinetic = float(r["kinetic"])
                self.assertAlmostEqual(required - kinetic, float(r["gap"]),
                                       delta=8*ulp(max(x, abs(kinetic), abs(required))))
                half = rows[idx, theta, j, 0.5]
                self.assertLess(abs(float(r["delta"]) - float(half["delta"])), 1e-17)
                if theta == 1 and j in (2, 6):
                    mid = rows[idx, 0.5, j, scale]
                    combined = (1+B)*float(mid["mass"])/m*float(mid["required"]) + required
                    ref = joint[idx]["chem_H2" if j == 2 else "chem_HD"]
                    self.assertAlmostEqual(combined, float(ref), delta=2e-15)


if __name__ == "__main__":
    unittest.main()
