import math
import unittest

from velocity_export import correction


class FixedFaceRates(unittest.TestCase):
    def test_uniform_homologous_cloud(self):
        # Constant density and u=ar give dM/dt = -3aM, hence +3a²r.
        r = [0.,1.,1.2,2.,3.]
        for a in (-.1,.1):
            rate = correction(r,[a*x for x in r],[4.]*4,4.)
            for x,c in zip(r[1:-1],rate,strict=True):
                self.assertAlmostEqual(c,3*a*a*x)

    def test_donor_switch(self):
        r = [0.,1.,2.]
        # Only the outer boundary can supply mass to this dual volume.
        for sign in (-1,1):
            c, = correction(r,[0.,1.,sign],[2.,2.],5.)
            donor = 5 if sign<0 else 2
            self.assertAlmostEqual(c,sign*4*math.pi*4*donor/(2*4*math.pi*8/3))
