import math
import unittest

from core_gradient import gradient, logmean, particles
from core_stencil import G, stencil


class CoreTests(unittest.TestCase):
    def test_uniform_sphere(self):
        r = [0.] + [math.exp(.06*i) for i in range(40)]
        m = [4*math.pi*x**3/3 for x in r]
        u = [-.1*math.sqrt(4*math.pi*G/3)*x for x in r]
        p = [2*math.pi*G/3*(r[-1]**2-.6*(b**5-a**5)/(b**3-a**3))
             for a,b in zip(r,r[1:])]
        args = (m,r,u,[1.]*40,p)
        for s in (1,2,4,5):
            result = stencil(*args,18,s)
            self.assertAlmostEqual(result[4],result[2],places=11)
            self.assertAlmostEqual(result[5],-.01*result[3],places=13)
        with self.assertRaises(ValueError):
            stencil(*args,1,1)
        m[19] *= 2
        with self.assertRaises(ValueError):
            stencil(*args,18,1)

    def test_pressure_budget(self):
        a = (2.,300.,4.,(2.,-.5))
        for p in (4.,5.):
            b = (1.,300.,p,(1.,-.2))
            terms = gradient(a,b)
            self.assertAlmostEqual(math.fsum(terms),4.-p)
            self.assertEqual(terms[1],0.)
            for x,y in zip(terms,gradient(b,a)):
                self.assertAlmostEqual(x,-y)
        self.assertEqual(logmean(1.,1.),1.)
        with self.assertRaises(ValueError):
            logmean(1.,0.)

    def test_particle_count(self):
        q = particles([1.]+[0.]*18,[.1,.8,0.,0.,0.,0.])
        self.assertAlmostEqual(math.fsum(q)/q[0],.7)
