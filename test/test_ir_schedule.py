"""Independent checks on the prescribed finite-speed IR benchmark."""
from decimal import Decimal as D, localcontext
import unittest

from check_ir_schedule import C, attenuation, backtrack, profile, reference


class Characteristics(unittest.TestCase):
    def test_transport_across_a_turn(self):
        # One transparent shell, length 2 on each half chord. A photon
        # exiting after 3 length units came from the inward half.
        ray=[(D(2),D(0),D(0),D(m),D(1),D(2)) for m in (5,7)]
        self.assertEqual(backtrack(ray,2,D(1),D(0)),(7,7))
        self.assertEqual(backtrack(ray,2,D(3),D(0)),(5,5))
        self.assertEqual(backtrack(ray,2,D(5),D(0)),(0,0))

    def test_absorption_plus_source(self):
        with localcontext() as ctx:
            ctx.prec=64
            segment=(D(3),D(2),D(4),D(5),*attenuation(D(2),D(3)))
            ray=[segment,segment]
            # Two successive exponentials and a single exponential
            # need only agree after rounding to the reported Float64.
            self.assertEqual(float(backtrack(ray,2,D(4),D(0))[0]),float(2+3*D(-8).exp()))
            self.assertEqual(float(backtrack(ray,2,D(7),D(0))[0]),float(2-2*D(-12).exp()))

    def test_linear_limit_and_shortage(self):
        # Transparent medium, initial linear ramp with mean 4.
        values=[profile(D(4),D(0),D(0),D(1),D(4),D(i)) for i in (0,2,4)]
        self.assertEqual(values,[2,4,6])
        # Limit the slope so the incoming total is zero, retaining the mean.
        values=[profile(D(0),D(1),D(0),D(3),D(4),D(i)) for i in (0,2,4)]
        self.assertEqual(values,[-1,0,1])

    def test_homogeneous_sphere(self):
        # No extinction. At equilibrium the emitted volume power must
        # cross every sphere. This tests disk weights and face indexing.
        with localcontext() as ctx:
            ctx.prec=64
            for n in (1,3,8):
                gas=[dict(r=D(i+1),chi=D(0),q=D(3),bath=D(0)) for i in range(n)]
                columns=[[D(0)]*(n*(n+1)//2) for _ in range(4)]
                for k,flux in enumerate(reference(gas,columns,D(3*n)),1):
                    self.assertEqual(flux,(float(C*k),)*3)
                # On the outer sphere each beam samples the same short length.
                flux=reference(gas,columns,D("0.25"))[-1]
                self.assertEqual(flux[0],float(3*C/16))
                self.assertEqual(flux[1],flux[0])


if __name__=="__main__":
    unittest.main()
