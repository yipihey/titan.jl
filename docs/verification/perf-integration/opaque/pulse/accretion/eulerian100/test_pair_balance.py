import math
import unittest

from pair_balance import advance, experiment, reference


class PairBalance(unittest.TestCase):
    def test_static_and_energy(self):
        for phase in (0., 1e-5, 1., 100., 2e8):
            self.assertEqual(advance(0j, phase), 0j)
            state = complex(-0.4, 0.7)
            # Squared norm measures kinetic plus elastic energy about balance.
            alpha = 1-math.sqrt(.5)
            expected = 1/(1+(alpha*phase)**4/(1+2*(alpha*phase)**2))
            self.assertAlmostEqual(abs(advance(state, phase)/state)**2/expected, 1.)

    def test_independent_pressure_solve(self):
        for times in ((.03, .09), (1., 2.), (1e7, 2e7)):
            # Unequal shells, omega = sqrt(2*(3+5)) = 4.
            expected = reference(2., 3., 5., .25, 2.**58, times)
            z = advance(advance(-1., 4*times[0]), 4*times[1])
            self.assertLess(abs(z-expected)/abs(expected), 32*math.ulp(1.))

    def test_offset_only_changes_absolute_storage(self):
        args = (2., 3., 5., .25)
        small, large = [experiment(*args, p, (.2, .3)) for p in (1., 2.**58)]
        self.assertLess(small[3], 1e-14)
        self.assertGreater(large[3], .1)
        self.assertEqual(small[4:6], large[4:6])
        self.assertGreater(large[-1], small[-1])

    def test_invalid_steps(self):
        for times in ((1.,), (1., 0.), (1., math.inf)):
            with self.assertRaises(ValueError):
                experiment(2., 3., 5., .25, 1., times)
