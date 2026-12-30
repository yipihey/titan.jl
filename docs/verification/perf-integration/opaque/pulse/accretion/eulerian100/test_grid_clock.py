import math
from pathlib import Path
import unittest
from unittest.mock import patch

from compare import rows
from grid_clock import report


class GridClockTests(unittest.TestCase):
    def test_reference(self):
        root = Path(__file__).parent
        prior = {float(r["rho_cgs"]):r for r in rows(root/"collapse.csv") if r["nz"]=="209"}
        checked = 0
        for r in rows(root/"grid_clock.csv"):
            if float(r["rho_c"]) < 1e-17:
                continue
            old = prior[float(r["rho_c"])]
            self.assertEqual(old["right"],r["right_step"])
            for key in ("T_K","xH2"):
                self.assertTrue(math.isclose(float(r[key]),float(old[key]),rel_tol=5e-8))
            checked += 1
        self.assertEqual(checked,16)

    def test_sub_spacing_delay(self):
        def sample(root, thresholds):
            yield thresholds[0],1,1e14,root*.001,1.,200.,.01,2.
        with patch("grid_clock.central",return_value=(3.4e-21,200.,.01)), patch("grid_clock.crossings",sample):
            a,b = report([0,1])
        self.assertEqual(a[4],0.)
        self.assertAlmostEqual(b[4]/b[5],.001)
