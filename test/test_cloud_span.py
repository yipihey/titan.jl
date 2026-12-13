"""Finite-span controls for a resolved and an unresolved parcel gradient."""
import csv
import math
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from cloud_span import sample, spans


class CloudSpan(unittest.TestCase):
    def test_constant_gradient(self):
        radii = [0.1, 0.2, 0.3, 0.8, 1.5]
        for slope in (-2., 0., 3.):
            values = [1+slope*x for x in radii]
            for distance in (0.01, 0.2, 0.35):
                measures = spans(radii, values, 3, 0.5, distance, float)
                for v in measures.values():
                    self.assertAlmostEqual(v, slope*distance)
        with self.assertRaises(ValueError):
            spans(radii, values, 3, 0.5, 0.6, math.log)

    def test_cloud(self):
        folder = ROOT / "docs" / "verification"
        base = folder / "continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy"
        rows = list(sample(base))
        with (folder / "cloud-span.csv").open() as file:
            saved = list(csv.DictReader(file))
        self.assertEqual(len(rows), 64)
        for r, q in zip(rows, saved, strict=True):
            for name, value in r.items():
                if isinstance(value, str):
                    self.assertEqual(value, q[name])
                else:
                    self.assertAlmostEqual(value, float(q[name]), places=13)
            if r["profile"] == "original" and r["fraction"] == 1:
                self.assertGreater(r["local"], 0)
                for measure in ("inner", "outer", "centred"):
                    self.assertLess(r[measure], 0)
