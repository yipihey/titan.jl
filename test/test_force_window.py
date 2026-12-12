"""Run with python3 -B test/test_force_window.py."""

from pathlib import Path
import sys
import math
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from force_window import measure, windows
from compare_cloud_forces import shared_faces
from abn02_density import shell_particles


class ForceWindowTest(unittest.TestCase):
    def setUp(self):
        self.step = dict(step="1", t_s="2", dt_s="1", rho_c="1", T_c="100")
        self.fields = dict(
            logrho=(0., 0., -1.), logm_o=(0., 1., 2.), logr_o=(0., 1., 2.),
            cv_mach=(0., 0.1, 0.2), mom_gravity=(-1., -1., float("nan")),
            mom_pressure=(2., -1., float("nan")), mom_net=(1., -2., float("nan")),
            mom_radiation=(0.,)*3, mom_viscosity=(0.,)*3, mom_advection=(0.,)*3,
        )

    def test_nested_faces(self):
        self.assertEqual(shared_faces([0, 1, 3], [0, 1, 2, 3]), [0, 1, 3])
        for r in ([0, 1, 2], [0, 0.5, 3], [0, 1, 1, 3], [0, 2, 1, 3]):
            with self.assertRaises(ValueError):
                shared_faces([0, 1, 3], r)

    def test_density_integral(self):
        # At r=1 take n=1 and integrate to r=2, including the logarithmic case.
        for outer, integral in [(1, 7/3), (1/4, 1), (1/8, math.log(2)), (2, 15/4)]:
            self.assertAlmostEqual(shell_particles(1, 2, 1, outer)/(4*math.pi), integral)

    def test_interior_dual_moments(self):
        inner = measure(self.fields, self.step, shells=2)
        contour = measure(self.fields, self.step, 0.5)
        self.assertEqual(contour, dict(inner, fraction=0.5))
        self.assertEqual(inner["net"], 1.)
        whole = measure(self.fields, self.step, shells=3)
        # The two interior weights are 1*(10-0)/2 and 10*(100-1)/2.
        self.assertEqual(whole["pressure"], (10 - 495) / 500)
        self.assertEqual(whole["net"], (5 - 990) / 500)
        self.assertEqual(whole["net_absolute"], (5 + 990) / 500)

    def test_fixed_radius_with_changing_density(self):
        other = dict(self.fields, logrho=(0., -1., -1.))
        rows = list(windows([(self.fields, self.step), (other, self.step)], [2, 3]))
        self.assertEqual(rows[:2], rows[2:])
        other["logr_o"] = (0.1, 1., 2.)
        with self.assertRaisesRegex(ValueError, "same grid"):
            list(windows([(self.fields, self.step), (other, self.step)], [2]))

    def test_invalid_selections(self):
        for selection in ({}, {"shells": 1}, {"shells": 4}, {"shells": 2, "fraction": 0.5}):
            with self.assertRaises(ValueError):
                measure(self.fields, self.step, **selection)


if __name__ == "__main__":
    unittest.main()
