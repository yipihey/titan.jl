import math
import unittest

from shell_binding import G, coefficients, energy, jump, face, sample
from spacing import H, flow


class ShellBinding(unittest.TestCase):
    def test_sphere(self):
        r = [0., .2, 1., 1.01, 2., 3., 10.]
        m = [x**3 for x in r]
        self.assertAlmostEqual(energy(m,r)/(-G*m[-1]**2/r[-1]), .6)
        # For uniform density the potential is a constant plus G r² / 2
        # in these units. Average it independently on each side of a face.
        def mean_r2(a,b):
            return .6*(b**5-a**5)/(b**3-a**3)
        for j in range(1,len(r)-1):
            delta = jump(m,r,j,m[j]-m[j-1],m[j+1]-m[j])
            a,b,c = r[j-1:j+2]
            self.assertAlmostEqual(delta/G,(mean_r2(b,c)-mean_r2(a,b))/2)
        self.assertAlmostEqual(coefficients(1.,math.nextafter(1.,2.))[0],1.)
        with self.assertRaises(ValueError):
            coefficients(1.,1.)

    def test_binding_rate(self):
        # Exact centred difference of a quadratic. Positive mass flux
        # reduces enclosed mass. Test simultaneous inward and outward flow.
        r = [0.,1.,1.5,3.,5.]
        m = [0.,2.,3.,4.,8.]
        flux = [0.,-.1,.2,-.3,0.]
        def state(t):
            return [x-t*f for x,f in zip(m,flux)]
        rate = (energy(state(1),r)-energy(state(-1),r))/2
        total = sum(flux[j]*jump(m,r,j,m[j]-m[j-1],m[j+1]-m[j]) for j in range(1,4))
        self.assertAlmostEqual(rate/total,1.,places=12)

    def test_uniform_log_tracer(self):
        for case in ("fine","coarse"):
            data,band = flow(case,1,H,gas=1e-15)
            j = band.start
            h = math.log(data[1][j+1]/data[1][j])
            nodal,shell = face(data,j)[0]
            self.assertAlmostEqual((1-shell)/(1-nodal),3/(1+2*math.cosh(h)),places=12)

    def test_refinement(self):
        for case in ("jump","ramp","fine","coarse"):
            coarse = sample(*flow(case,4,H),tracer=True)
            fine = sample(*flow(case,8,H),tracer=True)
            for x,y in zip(coarse,fine):
                self.assertLess(abs(y),abs(x))
