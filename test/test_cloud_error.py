"""Analytic checks of the shifted log error decomposition."""
import math
import unittest

from check_cloud_error import GAMMA, split_winner
from cloud_step_limits import cooling_error


def sample(a,b,c):
    return split_winner(dict(step=1,attempt=1,accepted=0,family="x",component=2,k=1,
                             value=0,weight=1.,rtol=.005,scale=.05,before=a,mid=b,after=c))


class AbundanceCurvature(unittest.TestCase):
    def test_affine_fraction(self):
        for a,c in [(.125,.375),(.375,.125)]:
            r = sample(a,a+GAMMA*(c-a),c)
            self.assertLess(r["log_term"],0)
            self.assertEqual(r["stage_term"],0)

    def test_equal_endpoints(self):
        for b in (0.,.25):
            r = sample(.125,b,.125)
            self.assertEqual(r["log_term"],0)
            expected = math.log(.175/(b+.05))/(3*GAMMA*.005)
            self.assertAlmostEqual(r["stage_term"],expected,places=12)

    def test_affine_shifted_log(self):
        a,c = .125,.375
        b = (a+.05)**(1-GAMMA)*(c+.05)**GAMMA-.05
        r = sample(a,b,c)
        self.assertLess(r["log_term"],0)
        self.assertGreater(r["stage_term"],0)
        self.assertAlmostEqual(r["signed_total"],0,places=12)

    def test_other_family(self):
        r = split_winner(dict(step=2,attempt=1,accepted=0,family="rho",component=0,k=3,value=2.))
        self.assertNotIn("stage_term",r)

    def test_linear_cooling(self):
        for drop in (.125,.25,.5):
            r = split_winner(dict(step=1,attempt=1,accepted=1,family="T",component=0,k=1,
                                  value=0,weight=1.,rtol=.005,scale=0.,before=4.,
                                  mid=4.-GAMMA*4*drop,after=4.-4*drop))
            self.assertAlmostEqual(r["log_term"],-cooling_error(drop,.005),places=12)
            self.assertEqual(r["stage_term"],0.)


if __name__=="__main__":
    unittest.main()
