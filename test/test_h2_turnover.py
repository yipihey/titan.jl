"""Manufactured TR-BDF2 mass changes for the H2 turnover decomposition."""
import math
import unittest

from check_h2_turnover import B, GAMMA, C2, contribution, history


def manufactured(x0,xg,x1,donor):
    # A shell gains mass from 1 to 2.5. Set each chemical source to the
    # amount required to reach the specified conserved abundance.
    m0,mg,m1=1.,1.5,2.5
    ms=mg+B*(mg-m0)
    xs=(mg*xg+B*(mg*xg-m0*x0))/ms

    def stage(m,x,end,y,dt,upwind):
        inflow=(end-m)/dt
        adv=inflow*upwind
        return dict(previous_mass=m,previous_fraction=x,mass=end,fraction=y,
                    dt=dt,inflow=inflow,advection=adv,mixing=0.,residual=0.,
                    chemistry=(end*y-m*x)/dt-adv)
    a=stage(m0,x0,mg,xg,GAMMA,(x0+xg)/2 if donor is None else donor)
    b=stage(ms,xs,m1,x1,C2,x1 if donor is None else donor)
    history(a,b)
    return contribution(a,b,x0,x1)


class Turnover(unittest.TestCase):
    def assert_roundoff(self,actual,expected):
        # Unit-scale inputs and fewer than 32 rounded operations on a
        # path through the two stages. This applies only to these cases.
        self.assertLessEqual(abs(actual-expected),32*math.ulp(1.))

    def test_uniform_time_dependent_reaction(self):
        result=manufactured(.25,.5,.75,None)
        self.assertEqual(result["advective"],0.)
        self.assert_roundoff(result["chemical"],.5)
        self.assert_roundoff(result["remainder"],0.)

    def test_dilution(self):
        result=manufactured(.75,(.75+.5*.25)/1.5,(.75+1.5*.25)/2.5,.25)
        self.assert_roundoff(result["chemical"],0.)
        self.assert_roundoff(result["advective"],-.3)
        self.assert_roundoff(result["remainder"],0.)


if __name__=="__main__":
    unittest.main()
