"""Independent integrals for the frozen face-power reconstruction."""
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ir_gradient import gradient_ray, mean_square, response


class Source(unittest.TestCase):
    def test_response(self):
        # Integrate the polynomial analytically at high precision. No
        # use of the double-precision small-depth series in the reference.
        with localcontext() as ctx:
            ctx.prec = 100
            for depth in (1.e-12,.1,math.nextafter(1.,0.),1.,5.,500.):
                d = Decimal(depth)
                e = (-d).exp()
                m0 = 1-e
                m1 = (1-(1+d)*e)/d
                m2 = (2-(2+2*d+d*d)*e)/(d*d)
                exact = m0/4-m1*Decimal(3)/2+m2
                # The expected value may cancel. Bound the absolute
                # roundoff on the sum of the natural integral scales.
                self.assertAlmostEqual(response(.75,1.,depth,.25),float(exact),
                                       delta=16*math.ulp(float(m0)))

    def test_opaque_limit(self):
        # Only the outer-face source survives as absorption tends to infinity.
        for inner in (0.,.25,.875):
            for lo,hi in ((0.,inner),(inner,1.)):
                if lo==hi:
                    continue
                actual = gradient_ray(lo,hi,inner,1.e12,64)
                self.assertAlmostEqual(actual,1-mean_square(inner,1.),delta=3.e-12)

    def test_turning_annulus(self):
        # A quadratic source across a full unit ball. A constant-volume
        # source plus a zero-mean gradient must recover the exact
        # emergent intensity at every impact parameter.
        for a in (1.,10.,100.):
            for mu in (.001,.25,.5,1.):
                average = a/2*(1-mean_square(0.,1.))
                result = average*(-math.expm1(-2*a*mu))-a/2*response(mu,2*mu,a,.4)
                expected = mu-1/a+(mu+1/a)*math.exp(-2*a*mu)
                self.assertAlmostEqual(result,expected,delta=32*math.ulp(a))


if __name__=="__main__":
    unittest.main()
