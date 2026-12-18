"""Exact arithmetic checks on the offline continuum response."""
from fractions import Fraction
import math
import unittest

from check_continuum_refinement import B,C,NG,response,stage_response


class Response(unittest.TestCase):
    def test_stiff_and_transparent(self):
        for theta in (.5,1.):
            for z in (0.,2.**-55,1.,2.,2.**56):
                for old,error in ((0.,2.),(1.,-.25),(-1.,.5)):
                    x,q = response(old,error,z,theta)
                    # Solve for the time-centered energy first with rational
                    # arithmetic. No loss even for the nearly alternating TR state.
                    y = Fraction(old-theta*error)/(1+Fraction(z)*Fraction(theta))
                    heat = Fraction(z)*y
                    shift = Fraction(old-error)-heat
                    for actual,want in ((x,float(shift)),(q,float(heat))):
                        self.assertLessEqual(abs(actual-want),2*math.ulp(want))

    def test_weighted_heat_and_storage(self):
        for z in (0.,1.,2.**56):
            old = 0.125
            for defect in (1.,0.,-.375):
                mid,q1 = response(old,defect,z,.5)
                end,q2 = response(mid+B*(mid-old),0.,z/2,1.)
                self.assertAlmostEqual(end-old+(1+B)*(defect+q1)+q2,0.)
                old = end

    def test_gas_sign(self):
        # Use V = c and h = dm = kappa = 1 in cgs, giving exactly
        # unit absorption depth in floating point. A positive power
        # residual of two calls for one erg less stored and absorbed.
        cell = [dict(k=1,theta=1.,dt=1.,tol=1.,dm=1.,cs=1.,kap=1.,
                     volume=C,combined=False,energy=4./C,power=2. if g==0 else 0.,
                     temp=0.,masked=False) for g in range(NG)]
        shift,plain = stage_response(cell,[0.]*NG)
        self.assertEqual(shift,[-1.]+[0.]*(NG-1))
        self.assertEqual(plain["heat_over_tol"],-1.)
        self.assertEqual(plain["gas_after"],1.)
        for r in cell:
            r.update(combined=True,temp=2.)
        _,summed = stage_response(cell,[0.]*NG)
        self.assertEqual(summed,dict(plain,combined=True))


if __name__=="__main__":
    unittest.main()
