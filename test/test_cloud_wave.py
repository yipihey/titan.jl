"""Independent checks of the local radiation response."""
import math
import unittest

from check_cloud_wave import angular, moments, response


class RadiationWave(unittest.TestCase):
    def test_quadrature(self):
        # Direct integral over direction cosine, Simpson error O(N^-4).
        def integrate(a,s,y):
            n = 8192
            j = p = 0j
            for i in range(n+1):
                mu = 2*i/n-1
                weight = 1 if i in (0,n) else (4 if i%2 else 2)
                intensity = weight/complex(a+s,y+mu)
                j += intensity
                p += intensity*mu**2
            return j/(3*n-s*j),p/(3*n-s*j)
        for a,s,y in ((0.05,0.,0.6),(0.2,0.1,-0.2),(0.01,0.8,0.),
                      (2.,14.,0.003),(1.,14.99,0.02)):
            for analytic,quad in zip(angular(a,s,y),integrate(a,s,y)):
                self.assertLess(abs(analytic-quad),2e-12*abs(quad))

    def test_moment_system(self):
        a,b,f = 0.1,1.7,0.63
        for y in (-0.9,0.,1.e-10,0.3):
            e,p = moments(a,b,f,y)
            flux = -1j*p/complex(b,y)
            self.assertLess(abs(complex(a,y)*e+1j*flux-1),5.e-16)
            self.assertEqual(p,f*e)

    def test_limits(self):
        for t in (1e-16,0.1,1.,15.99,16.,1.e6):
            j,p = angular(t,0.,0.)
            self.assertAlmostEqual(j.real,math.atan(1/t),places=14)
            self.assertEqual(j.imag,0.)
        # Nearly pure scattering. Diffusion escape = 1/(3*t) in these units.
        s = 1.e13
        for a in (0.,1/s,1.):
            for j,p in (angular(a,s,0.),moments(a,a+s,1/3,0.)):
                self.assertAlmostEqual(j.real*(a+1/(3*s)),1.,places=13)
                self.assertAlmostEqual((p/j).real,1/3,places=13)
        for a,s in ((1.e-14,2.e-7),(0.4,23.)):
            plus = angular(a,s,0.002)
            minus = angular(a,s,-0.002)
            self.assertEqual(plus,tuple(v.conjugate() for v in minus))

    def test_independent_sources(self):
        g = dict(rho=1.,c=1.,lte=1.,absorption=1.,transport=1.,
                 eddington=1/3,scatter=0.,weight=1.)
        d = dict(eg=2.,pg=1.,continuum=1.,line=-1.)
        for method in ("moments","angular"):
            r = response([g],[d],1.,method,0.)
            self.assertEqual(r["in_phase"],0.)
            self.assertGreater(r["upper"],0.)
            r = response([g],[dict(d,line=0.)],1.,method,0.)
            self.assertAlmostEqual(r["in_phase"]/r["lte"],r["planck"])
            self.assertAlmostEqual(r["in_phase"],r["upper"])

    def test_weak_net_gain(self):
        # Thin net gain at a finite wavenumber with positive extinction.
        for kernel in (lambda a: angular(a,0.1,0.),lambda a: moments(a,0.1,1/3,0.)):
            self.assertGreater(kernel(-0.01)[0].real,kernel(0.)[0].real)
        with self.assertRaises(ValueError):
            moments(-0.5,1.,1/3,0.)
        with self.assertRaises(ValueError):
            angular(-0.1,0.01,0.)

    def test_invalid(self):
        for args in ((0.,0.,0.),(-1.,2.,0.),(1.,2.,1.)):
            with self.assertRaises(ValueError):
                angular(*args)
        with self.assertRaises(ValueError):
            moments(1.,0.,1.,0.)
