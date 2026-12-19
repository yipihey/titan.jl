from math import exp, fsum, pi, sqrt
import unittest

from check_optical_exchange import secant
from check_optical_lines import doppler_depth, doppler_factor, C, H_PLANCK, EV_ERG


class OpticalExchange(unittest.TestCase):
    def test_low_words(self):
        self.assertEqual(secant((2,4,1.,-2.**-60),(10,4,1.,2.**-60)),2.**-60)
        self.assertEqual(secant((2,4,2.,0.),(10,4,1.,0.)),-.5)
        for end in ((2,4,1.,0.),(3,5,1.,0.)):
            with self.assertRaises(ValueError):
                secant((2,4,1.,0.),end)

    def test_velocity_gradient(self):
        self.assertEqual(doppler_factor(0),1.)
        # Simpson integration of the local profile in the midpoint frame.
        n=4096
        for shear in (.01,1.1,7.,32.):
            avg=fsum((1 if i in (0,n) else 2 if i%2==0 else 4)*
                     exp(-(shear*(i/n-.5))**2) for i in range(n+1))/(3*n)
            self.assertAlmostEqual(doppler_factor(shear),avg,places=14)
            self.assertEqual(doppler_factor(shear),doppler_factor(-shear))

    def test_oscillator_strength(self):
        # Recreate the oscillator-strength construction in AtomTables.
        charge=4.80320471257e-10
        mass=9.1093837015e-28
        f=.3
        ev=1.89
        freq=ev*EV_ERG/H_PLANCK
        v=9.e5
        a=8*pi**2*charge**2/(mass*C**3)*freq**2*f/3
        cross=sqrt(pi)*charge**2/(mass*C)*f/(freq*v/C)
        row=dict(ev=ev,pref=ev*EV_ERG*a,g_ratio=3,w=1.,nl=4.,nu=0.,l=2)
        self.assertAlmostEqual(doppler_depth(row,1e12,v)/(4e12*cross),1.,places=14)
        self.assertEqual(doppler_depth(dict(row,nu=12.),1e12,v),0.)
        self.assertLess(doppler_depth(dict(row,nu=13.),1e12,v),0.)
        with self.assertRaises(ValueError):
            doppler_depth(dict(row,l=1),1e12,v)


if __name__=="__main__":
    unittest.main()
