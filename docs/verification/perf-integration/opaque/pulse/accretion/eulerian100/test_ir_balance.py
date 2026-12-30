import unittest

from ir_balance import cold_hd, verify


class TestIRBalance(unittest.TestCase):
    def test_cold_balance(self):
        r = dict(T=8., rho=1.e-9, xH2=.9999)
        f = dict(logXH=[-.125], logXD=[-4.5], xHD=[.9], xHp=[1e-9])
        ir = dict(E=7.565733250033928e-15 * 8**4)
        self.assertEqual(cold_hd(r, ir, f, 0), 0.)
        ir["E"] *= 2
        warm = cold_hd(r, ir, f, 0)
        self.assertGreater(warm, 0.)
        r["T"] = 4.
        self.assertAlmostEqual(cold_hd(r, ir, f, 0)/warm, 31.)
        r["T"] = 11.
        with self.assertRaises(ValueError):
            cold_hd(r, ir, f, 0)

    def test_exchange(self):
        ir = dict(E=1., kap_E=1/2.99792458e10, continuum=.75, emiss=.25, line=-.5)
        self.assertAlmostEqual(verify(dict(ir=.25), ir, 0.), 1.)
        with self.assertRaisesRegex(ValueError, "split"):
            verify(dict(ir=.75), ir, 0.)
        with self.assertRaisesRegex(ValueError, "energy"):
            verify(dict(ir=.25), ir, -1.)
        with self.assertRaisesRegex(ValueError, "continuum"):
            verify(dict(ir=.25), dict(ir, emiss=-.25), 0.)
