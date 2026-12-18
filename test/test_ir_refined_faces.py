"""Analytic controls for uncollided transport and its two implicit stages."""
from decimal import Decimal, localcontext
from math import pi, ulp
import unittest

from check_ir_refined_faces import C, propagate, pulse, response


class FacePulse(unittest.TestCase):
    def test_kernels(self):
        # Independent antiderivatives, including signed extrapolated inputs.
        # Allow one rounding per operation in the factored binary64 result.
        with localcontext() as ctx:
            ctx.prec = 90
            for x in (2.**-40, .25, 1., 32.):
                for y in (2.**-35, .5, 4., 32.):
                    d = Decimal(x)
                    u = Decimal(y)
                    amp = -d/(d.exp()-1)
                    # Unit chord, unit delay, no further extinction.
                    ref = (amp, -(1-(-d).exp())/d,
                           amp*((-u).exp()-(-2*u).exp()),
                           amp*((1+u)*(-u).exp()-(1+2*u)*(-2*u).exp()))
                    for a,b in zip(pulse(1.,1.,x,0.,-1.,1/y),ref,strict=True):
                        self.assertAlmostEqual(a,float(b),delta=16*ulp(float(b)))

    def test_transparent_sphere(self):
        # Unit uniform energy density. Integrated energy per surface area
        # is volume/area. Opposite halves join into one top-hat in time.
        row = dict(area=pi,length=2/3,inward=1.,outward=1.,chi=0.)
        z = propagate([0.,1.],[row],2.,0)
        for key in ("direct","stored","uniform"):
            self.assertAlmostEqual(z[key],1/3,delta=4*ulp(1/3))
        single = pulse(4/3,0.,0.,0.,1.,2.)
        for k,x in zip(("implicit","twice"),single[2:],strict=True):
            self.assertAlmostEqual(z[k],C*x/4,delta=8*ulp(z[k]))

    def test_stationary_and_stiff_limits(self):
        # A constant input survives both kernels. For a short pulse,
        # the coefficient of the first kernel is the implicit time ratio.
        self.assertEqual(response(dict(implicit=1.,twice=1.)),(1.,1.))
        end,mean = response(dict(implicit=1.,twice=0.))
        self.assertLess(end,0.)
        self.assertAlmostEqual(mean,1-2**-.5,delta=4*ulp(mean))


if __name__=="__main__":
    unittest.main()
