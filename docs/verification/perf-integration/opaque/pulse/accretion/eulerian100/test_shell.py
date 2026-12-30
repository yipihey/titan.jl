import unittest

from shell_summary import TERMS, integrate


class ShellBudget(unittest.TestCase):
    def setUp(self):
        row = dict.fromkeys(TERMS, 0.)
        row.update(e=-10., T=8., time=2.**54, time_lo=0., gap=0., gravity=-3., h2=1., total=-2.)
        self.rates = {(1, 0): row, (1, 1): dict(row, e=-13., T=6., time_lo=1., gravity=-5., total=-4.)}
        self.changes = {(1, 1): dict(dt=1., de=-3., dT=-2., temperature=-2., other=-1., order_spread=0.)}

    def budget(self):
        return integrate(self.rates, self.changes, {1: 1.}, 1, 0, 1)

    def test_compensated_clock_and_signed_powers(self):
        result = self.budget()
        self.assertEqual(result["gravity"], -4.)
        self.assertEqual(result["remainder"], 0.)

    def test_double_counted_line(self):
        self.rates[1, 1]["h2"] *= 2
        with self.assertRaisesRegex(ValueError, "residual"):
            self.budget()

    def test_wrong_duration(self):
        self.rates[1, 1]["time_lo"] = 0.
        with self.assertRaisesRegex(ValueError, "clock"):
            self.budget()

    def test_missing_other_energy(self):
        self.changes[1, 1]["other"] = 0.
        with self.assertRaisesRegex(ValueError, "EOS"):
            self.budget()
