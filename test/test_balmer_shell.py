"""Analytic and geometric controls on the frequency-resolved shell test."""
from dataclasses import replace
from math import exp, expm1, factorial, fsum, pi, sqrt
import unittest

from balmer_shell import Layer, paths, ray, solve
from compare_cloud_states import shell_volume


def sphere(depth):
    # Expand the exact emergent intensity 1-exp(-2 tau mu exp(-x²))
    # and integrate each power over the projected disc and all x.
    return fsum(3*(-2*depth)**(j-1)/(factorial(j)*(j+2)*sqrt(j)) for j in range(1,48))


class BalmerShell(unittest.TestCase):
    def test_volume(self):
        for a,b in ((0,1),(1,1.3),(100,101)):
            points=list(paths(a,b,32))
            v=fsum((hi-lo)*weight for _,lo,hi,weight,_ in points)
            self.assertAlmostEqual(v/shell_volume(a,b),1.,places=12)
            for inward,r in ((True,a),(False,b)):
                area=fsum(w for *_,w,inner in points if inner==inward)
                self.assertAlmostEqual(area/(pi*b*b),(r/b)**2,places=13)

    def test_line_only_sphere(self):
        for depth in (1.e-9,.05,.5,2.):
            layer=Layer(0.,1.,0.,0.,depth,0.,1.,0.)
            p=solve(layer,angles=12,pieces=1,panels=3)
            self.assertAlmostEqual(p["net"],sphere(depth),places=11)
            self.assertEqual(p["deposit"],0.)
            self.assertEqual(p["inward"],0.)
            self.assertAlmostEqual(p["net"],p["outward"],places=13)

    def test_mixed_constant_ray(self):
        # Integrate the two absolute intensities separately on one ray.
        for a,c in ((.2,1.2),(12.,.2),(1.e6,300.)):
            for l,b in ((1.,.01),(.1,5.),(-1.,-.3)):
                s=(a*l+c*b)/(a+c)
                mean=s*(1+expm1(-a-c)/(a+c))
                background=b*(1+expm1(-c)/c)
                expected=(a*(l-mean),c*(mean-background),
                          s*(1-exp(-a-c))-b*(1-exp(-c)))
                for n in (1,16):
                    actual=ray(0.,[0.]*n,a/n,c/n,l,b)
                    for x,y in zip(expected,actual,strict=True):
                        self.assertAlmostEqual((x-y)/max(1.,abs(x)),0.,places=11)

    def test_motion_and_equilibrium(self):
        layer=Layer(2.,3.,-1.,-3.,1.e5,1.,0.,0.)
        def run(**opts):
            return solve(replace(layer,**opts),angles=8,pieces=12,panels=2)
        self.assertTrue(all(v==0. for v in run().values()))
        # Positive continuum contrast alone drives net line absorption.
        hot=run(continuum=1.)
        self.assertLess(hot["net"],0.)
        self.assertLess(abs(hot["gap"]),1.e-15)
        reverse=run(continuum=1.,u_inner=1.,u_outer=3.)
        for key in hot:
            self.assertAlmostEqual(hot[key],reverse[key],places=14)
        with self.assertRaises(ValueError):
            run(line_depth=-1.)


if __name__=="__main__":
    unittest.main()
