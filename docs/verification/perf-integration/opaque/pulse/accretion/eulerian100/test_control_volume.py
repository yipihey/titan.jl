import unittest

from control_volume import SOURCES, budget, sample


class TestVolume(unittest.TestCase):
    def setUp(self):
        # Steady inward mass flow of 2 g/s. Each shell loses 3 erg/g.
        self.f = {}
        self.r = {}
        for step in range(3):
            for k in (1, 2):
                e = -1e13+3*k
                self.f[k, step] = dict(dm=3., inner=-2., outer=-2.,
                                       e_inner=e, e_outer=e+3.)
                row = dict.fromkeys(SOURCES, 0.)
                row.update(e=e, advect=2., gravity=-2.)
                self.r[k, step] = row

    def test_flow(self):
        for offset in (0., 1e13):
            for r in self.r.values():
                r["e"] += offset
            for f in self.f.values():
                f["e_inner"] += offset
                f["e_outer"] += offset
            b = budget(self.r, self.f, {1: 1., 2: 3.}, 1, 2, 0, 2)
            self.assertEqual(b["incoming_g"], 8.)
            self.assertEqual(b["exit_minus_entry"], -6.)
            self.assertEqual(b["gravity"], -6.)
            self.assertEqual(b["remainder"], 0.)

    def test_changing_mass(self):
        f = self.f[1, 0]
        f.update(inner=-1., e_inner=f["e_outer"])
        self.r[1, 0]["advect"] = 1.
        _, _, p = sample(self.r, self.f, 0, 1, 1, f["e_outer"]-8.)
        self.assertEqual(p["ei"]-p["eo"], 8.)

    def test_bad_face(self):
        self.f[1, 0]["e_outer"] += 1.
        with self.assertRaisesRegex(ValueError, "shared face"):
            sample(self.r, self.f, 0, 1, 2, 0.)

    def test_bad_power(self):
        self.r[1, 0]["advect"] *= -1
        with self.assertRaisesRegex(ValueError, "advective power"):
            sample(self.r, self.f, 0, 1, 2, -1e13)
