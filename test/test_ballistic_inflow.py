from math import log, pi, sqrt, ulp
import unittest

from check_ballistic_inflow import ballistic, minimum, SCHEMES


class BallisticInflow(unittest.TestCase):
    def test_exact_shell_average_and_dual_mass(self):
        # Geometric shell ratios give an independent closed form for the
        # van Leer reconstruction and for gravity work in a point field.
        for q in (1.5,1.3,1.1,1.01):
            r=ballistic(log(q),SCHEMES[0])
            d=2/(1+q**1.5)
            face=d*(1+2*(q**2.5-q)/((1+q)*(1+q**2.5)))
            dual=2*(q**1.5-q**-1.5)/(3*(q-1/q))
            mass=8*pi/3*(q**1.5-1)
            pressure=d*(1+q**-.5)**2*3/10
            pdv=4*pi*sqrt(2)*pressure*(q**1.5-1)
            gravity=-mass*sqrt(2)*(1+q**-2.5)*(1-face/dual)/2
            du=sqrt(2)*(1-q**-.5)
            flux=-4*pi*sqrt(2)*face
            kinetic=flux*du**2*(1/(1+q**1.5)-.5+(1-1/q)/8)
            self.assertAlmostEqual(r["flux_ratio"],face,places=14)
            self.assertAlmostEqual(r["inertia"],dual,places=14)
            self.assertAlmostEqual(r["gravity"],gravity/pdv,places=13)
            self.assertAlmostEqual(r["kinetic"],kinetic/pdv,places=13)

    def test_continuity_is_insufficient(self):
        for method in SCHEMES:
            r=ballistic(.25,method)
            self.assertAlmostEqual(r["flux_ratio"],r["outer_ratio"],places=14)
            self.assertNotEqual(r["gravity"],0.)

    def test_smooth_convergence(self):
        # Extrapolate the coefficient to remove its O(h) contribution.
        # The raw kinetic coefficient crosses its limit near the coarse grid.
        for key,limit in (("gravity",-185/432),("kinetic",5/72)):
            delta=abs(limit)
            for n in (1,2,4,8,16,32,64):
                h=.25/n
                def coefficient(x):
                    return ballistic(x,SCHEMES[0])[key]/x**2
                error=abs(2*coefficient(h/2)-coefficient(h)-limit)
                self.assertLess(error,delta)
                delta=error

    def test_other_reconstructions(self):
        for method in SCHEMES:
            a,b,c=[ballistic(.25/n,method) for n in (16,32,64)]
            for key in ("gravity","kinetic"):
                # The next term in an O(h²) expansion shrinks under halving.
                self.assertLess(abs(b[key]/c[key]-4),abs(a[key]/b[key]-4))

    def test_minimum(self):
        self.assertEqual(minimum({1:2.,2:1.,3:3.}),2)
        with self.assertRaisesRegex(ValueError,"boundary"):
            minimum({1:1.,2:2.,3:3.})
        with self.assertRaisesRegex(ValueError,"Unresolved"):
            minimum({1:2.,2:1.,3:1.+ulp(1.),4:3.})


if __name__=="__main__":
    unittest.main()
