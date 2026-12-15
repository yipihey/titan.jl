"""Analytic checks of the shifted log error decomposition."""
import math
import unittest

from check_cloud_error import GAMMA, C2, check_stages, split_winner
from check_step_growth import cauchy_flag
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


class StageRetries(unittest.TestCase):
    def setUp(self):
        ok = dict(reason="ok",relative=0.,thermal=0.,minimum_I=1.)
        self.trace = [dict(ok,dt=2*GAMMA,theta=.5,reason="direction",minimum_I=-.1),
                      dict(ok,dt=GAMMA,theta=.5),dict(ok,dt=C2,theta=1.)]

    def replay(self):
        return check_stages(self.trace,[(1.,[])],2.,dict(rejected_newton=1),1.e-6)

    def test_directional_retry(self):
        self.assertEqual(self.replay(),1.)

    def test_growth_requires_matching_clean_stages(self):
        a,b = (dict(r,niters=3,ncauchy=0) for r in self.trace[1:])
        stages = [dict(stage=name,newton=3,relative=0.,thermal=0.)
                  for name in ("midpoint","endpoint")]
        self.assertFalse(cauchy_flag([a,b],stages,1.))
        for first,last in ((1,0),(0,1)):
            self.assertTrue(cauchy_flag([dict(a,ncauchy=first),dict(b,ncauchy=last)],stages,1.))
        for bad in ([b,a],[a],[a,b,b],[a,dict(b,thermal=1.e-9)],[a,dict(b,dt=1.)],
                    [a,dict(b,reason="mean")],[a,dict(b,niters=2)],[a,dict(b,ncauchy=4)]):
            with self.subTest(trace=bad), self.assertRaises((ValueError,AssertionError)):
                cauchy_flag(bad,stages,1.)

    def test_inconsistent_sign(self):
        self.trace[0]["minimum_I"] = 1.
        with self.assertRaises(AssertionError):
            self.replay()

    def test_unclosed_stage(self):
        self.trace[2]["thermal"] = 2.e-6
        with self.assertRaises(AssertionError):
            self.replay()

    def test_extra_stage(self):
        self.trace.append(self.trace[-1])
        with self.assertRaises(AssertionError):
            self.replay()


if __name__=="__main__":
    unittest.main()
