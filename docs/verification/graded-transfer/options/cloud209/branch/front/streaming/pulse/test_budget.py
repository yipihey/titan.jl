import unittest

from budget import integrate
from compare_cloud_states import shell_volume
from budget import stored


class PulseBudgetTest(unittest.TestCase):
    def test_nonuniform(self):
        t = [0.,0.125,0.75,1.,3.]
        self.assertEqual(integrate(t,[2*x-1 for x in t]),(6.,6.))
        trap,quadratic = integrate(t,[x*x for x in t])
        self.assertGreater(trap,9.)
        self.assertAlmostEqual(quadratic,9.)

    def test_invalid(self):
        for t in ([0.,1.],[0.,2.,1.],[0.,0.,1.],[0.,1.,float("nan")]):
            with self.assertRaises(ValueError):
                integrate(t,[1.]*len(t))

    def test_segment_and_group(self):
        # Synthetic group values tag the two end shells. Neither adjacent
        # shells nor other groups' remainders may enter the sum.
        s = dict(r=list(range(171)),E_2=[0.]*170,radiation_lo=[1.]*1020)
        for i in range(162,169):
            s["radiation_lo"][6*i+1] = 0.
        for i in (161,162,168,169):
            s["E_2"][i] = 1.
        self.assertAlmostEqual(stored(s),shell_volume(162,163)+shell_volume(168,169))
