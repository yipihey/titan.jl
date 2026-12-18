"""Test central density matching independently of the number of inner shells."""
from fractions import Fraction
import unittest

from check_inner_collapse import at_density


def state(mass,temperature,fraction):
    centre = dict(mass_g=mass,temperature_mass_g_K=temperature*mass,
                  molecules=mass*fraction/2,hydrogen=mass,u_cm_s=-mass)
    # The full refined sphere and the original innermost shell are distinct.
    return [dict(centre,mass_g=10*mass),centre]


class CentralDensity(unittest.TestCase):
    def test_low_clock_and_extensive_weights(self):
        t = Fraction(10**16)
        when,w,profiles = at_density(state(1.,2.,1.),state(3.,6.,0.),t,t+1,2.)
        self.assertEqual((when-t,w),(Fraction(1,2),0.5))
        centre = profiles[1]
        self.assertEqual(centre["mass_g"],2.)
        self.assertEqual(centre["T_mass_K"],5.)
        self.assertEqual(centre["xH2"],0.25)
        self.assertEqual(centre["u_cm_s"],-2.)

    def test_require_bracket(self):
        a,b = state(2.,2.,1.),state(4.,4.,1.)
        self.assertEqual(at_density(a,b,1,2,4.)[1],1.)
        for args in ((a,b,1,2,1.),(a,b,1,2,5.),(a,b,2,1,3.),(b,a,1,2,3.)):
            with self.assertRaises(ValueError):
                at_density(*args)


if __name__=="__main__":
    unittest.main()
