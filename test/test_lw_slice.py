"""Synthetic limits of the endpoint-only LW screen."""
import math
import unittest

from lw_slice import GAMMA, weights


def state(lw,flux=0.):
    return dict(E_1=[1.],E_2=[0.],E_3=[lw],E_4=[0.],E_5=[0.],E_6=[0.],F_3=[0.,flux])


class Weights(unittest.TestCase):
    def test_midpoint_threshold(self):
        a,b,rtol = 2e-8,1e-8,0.0003125
        result = weights(state(a),state(b),rtol)
        midpoint = max(a,b)*result["midpoint_factor"]
        def error(e):
            start,stage,end = [math.log(v+0.05*(1+b)) for v in (a,e,b)]
            return (1-GAMMA)/3*abs((end-stage)/(1-GAMMA)-(stage-start)/GAMMA)/rtol
        # Bracket unity well above Float64 roundoff in the logarithms.
        self.assertLess(error(0.),1.)
        self.assertLess(error(midpoint*(1-1e-9)),1.)
        self.assertGreater(error(midpoint*(1+1e-9)),1.)
        self.assertEqual(result["energy_weight"],1.)
        self.assertEqual(result["flux_weight"],1.)

    def test_weak_energy_and_large_flux(self):
        weak = state(1e-16,2.99792458e10*1e-9)
        result = weights(weak,weak,0.005)
        self.assertAlmostEqual(result["energy_weight"],1e-6)
        self.assertEqual(result["flux_weight"],1.)

    def test_zero_or_bright(self):
        self.assertEqual(weights(state(1.),state(0.),0.005)["midpoint_factor"],0.)
        self.assertEqual(weights(state(0.),state(0.),0.005)["midpoint_factor"],math.inf)


if __name__ == "__main__":
    unittest.main()
