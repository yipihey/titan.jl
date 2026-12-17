"""Independent checks on the prescribed finite-speed IR benchmark."""
from decimal import Decimal as D, localcontext
import unittest

from check_ir_schedule import C, attenuation, backtrack, profile, reference
from check_ir_paths import average


class Characteristics(unittest.TestCase):
    def test_transport_across_a_turn(self):
        # One transparent shell, length 2 on each half chord. A photon
        # exiting after 3 length units came from the inward half.
        ray=[(D(2),D(0),D(0),D(m),D(1),D(2)) for m in (5,7)]
        self.assertEqual(backtrack(ray,2,D(1),D(0)),(7,7))
        self.assertEqual(backtrack(ray,2,D(3),D(0)),(5,5))
        self.assertEqual(backtrack(ray,2,D(5),D(0)),(0,0))
        # Two length units at 7, two at 5, then dark.
        self.assertEqual(average(ray,2,D(5),D(0)),(D(24)/5,)*2)

    def test_mean_absorption(self):
        with localcontext() as ctx:
            ctx.prec=64
            ray=[(D(3),D(2),D(4),D(5),*attenuation(D(2),D(3)))]*2
            for distance in map(D,(1,3,4,6,7)):
                length=min(distance,D(6))
                # Before the far boundary arrives the exit is 2+3 exp(-2s).
                # Later it stays at 2(1-exp(-12)).
                energy=2*length+3*(1-(-2*length).exp())/2
                energy+=2*(1-D(-12).exp())*(distance-length)
                self.assertEqual(float(average(ray,2,distance,D(0))[0]),float(energy/distance))

    def test_mean_steady_and_limited_profile(self):
        # At chi=0, length 4, q=1 and mean 4, the steady ramp
        # has exit 6. The constant solution rises from 4 at unit rate.
        def segment(mean,source):
            return (D(4),D(0),D(source),D(mean),D(1),D(4))
        self.assertEqual(average([segment(4,1)],1,D(2),D(0)),(5,6))
        # Only the old profile limits q to 0.5 to avoid a negative
        # incident intensity. The evolving profile still uses q=3.
        self.assertEqual(average([segment(0,3)],1,D(2),D(1)),(3,D("3.5")))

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
                early=reference(gas,columns,D("0.25"),average)[-1]
                self.assertEqual(early[0],float(3*C/32))
                self.assertEqual(early[1],early[0])


if __name__=="__main__":
    unittest.main()
