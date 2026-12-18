"""A two-shell solution with a single known angular jump."""
from decimal import Decimal, localcontext
from math import exp, expm1, pi, sqrt, ulp
import unittest

from check_matched_stages import B, integrate, stage_inputs
from check_exterior_step import C, coefficients, implicit_reference, reference


def sphere(jump):
    # r=1,2. Each annulus has one ray of the same half volume.
    # Unit equilibrium intensity and unit material and time extinction.
    inner = 2/3
    outer = (8-3*sqrt(3))*inner-inner
    x,y = 2*inner,2*outer
    inward = exp(-x)
    returning = 1-exp(-2*x)
    first = pi*jump*returning
    last = first*exp(-y)
    cells = [dict(k=1,r=1.,chi=1.,emit=0.,tie=.5,jump=jump,
                  predicted=-pi*jump*inward**2,matched=first,direct=first,target=first),
             dict(k=2,r=2.,chi=1.,emit=0.,tie=1.,jump=0.,
                  predicted=last,matched=last,direct=last,target=last)]
    shift = jump*(-expm1(-x))/x
    old = [1.]*6
    means = [1-shift,1.,1.,1-inward*shift,1+returning*jump*(-expm1(-y))/y,1.]
    return [0.,1.,2.],1.,cells,1.,old,means


class Matched(unittest.TestCase):
    def test_equilibrium_and_signed_jumps(self):
        for jump in (0.,.25,-.25):
            observed = integrate(*sphere(jump))
            # Small excesses can be lost on adding the unit background.
            for key in ("mean_error","power_error","target_error","energy_error"):
                self.assertLessEqual(observed[key],8*ulp(1.))
            if jump>0:
                self.assertEqual(observed["min_in_B"],1-jump)

    def test_mismatch(self):
        for key in ("matched","direct","predicted"):
            data = sphere(.25)
            data[2][0][key] *= -1
            with self.assertRaises(ValueError):
                integrate(*data)
        data = sphere(.25)
        data[2][1]["jump"] = 1.e-6
        with self.assertRaisesRegex(ValueError,"angular boundary"):
            integrate(*data)
        data = sphere(.25)
        data[-1][2] *= 2.
        with self.assertRaisesRegex(ValueError,"Reconstruction differs"):
            integrate(*data)
        with self.assertRaisesRegex(ValueError,"incident"):
            integrate(*sphere(1.))

    def test_means_and_extrapolation(self):
        a,b = stage_inputs([2.],[1.],[3.])
        self.assertEqual(a,([2.],[1.5]))
        self.assertEqual(b,([1.-B],[3.]))
        with self.assertRaises(ValueError):
            stage_inputs([1.],[1.],[])

    def test_light_front(self):
        # For a unit projected disk, the mean travel distance in
        # shell 2 is its intersected half volume divided by pi.
        length = (7-3*sqrt(3))*2/3
        for opacity in (0.,1.):
            grid = [0.,1.,2.]
            extinction = [0.,opacity]
            for nodes in (0,16,64):
                (mean,last,_), = reference(grid,extinction,2,1/C,nodes)
                self.assertEqual((mean,last),(0.,0.))
            (mean,last,steady), = reference(grid,extinction,2,2/C)
            self.assertAlmostEqual(steady,exp(-opacity*length))
            self.assertEqual(last,steady)
            self.assertAlmostEqual(mean,(1-length/2)*steady)
        with self.assertRaisesRegex(ValueError,"Bad source"):
            reference([0.,1.],[0.],1,1.)

    def test_continuous_path(self):
        # One implicit resolvent followed by a second gives an
        # exponential times a linear factor along the ray.
        x = (7-3*sqrt(3))*2/3/(1-sqrt(2)/2)
        (mean,last), = implicit_reference([0.,1.,2.],[0.,0.],2,1/C,1)
        self.assertAlmostEqual(last,exp(-x)*(1+2*(1+B)*x))
        self.assertAlmostEqual(mean,exp(-x)*(1+x/sqrt(2)))
        # Integrate the final inventory between the source and each
        # face. The missing mean power is exactly that stored energy.
        with localcontext() as ctx:
            ctx.prec = 96
            for steps in (1,2,4,8,16,32,64):
                avg,end,c = coefficients(steps)
                self.assertEqual(float(avg[0]),1.)
                for j,a in enumerate(avg):
                    expected = c*sum(end[j:])/steps
                    self.assertLessEqual(abs(float(a-expected)),ulp(float(expected)))


if __name__=="__main__":
    unittest.main()
