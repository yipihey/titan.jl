"""Exact delays and attenuation independent of the Julia propagator."""
from math import exp
import unittest

from check_illuminated import response
from test_matched_stages import sphere
from check_matched_stages import integrate


class Illuminated(unittest.TestCase):
    def test_observe_after_jump(self):
        for jump in (-.25,0.,.25):
            seen = []
            integrate(*sphere(jump),incident=lambda i,k,x:seen.append((i,k,x)))
            (i,k,total), = seen
            self.assertEqual((i,k),(1,2))
            self.assertAlmostEqual(total,1+jump*(1-exp(-8/3)))

    def test_delay_and_left_limit(self):
        # A signed pulse encounters a vacuum for exactly one stage.
        self.assertEqual(response([0,1,2,3],[0,1],[[0]*3],[-2,1,0]),
                         [(0,0),(-2,-2),(1,1)])
        self.assertEqual(response([0,1,2],[0,.25,.5],[[0,0],[0,0]],[0,-1]),
                         [(0,0),(-.5,-1)])
        self.assertEqual(response([0,1],[0,1],[[0]],[1]),[(0,0)])

    def test_stage_change_in_transit(self):
        # Unit flight. A photon launched at t in [0,1] spends 1-t
        # seconds at rate 1 and t seconds at rate 2.
        first,second = response([0,1,2],[0,1],[[1,2]],[-1,0])
        self.assertEqual(first,(0.,0.))
        self.assertAlmostEqual(second[0],exp(-2)-exp(-1))
        self.assertAlmostEqual(second[1],-exp(-2))

    def test_two_shells(self):
        # A time-independent absorber attenuates every delayed input equally.
        result = response([0,2,3],[0,.25,1],[[2,2],[4,4]],[3,-1])
        self.assertAlmostEqual(result[0][0],1.5*exp(-3.5))
        self.assertAlmostEqual(result[1][0],3*exp(-3.5))
        self.assertEqual(response([0,2,3],[0,.25,1],[[2,2],[4,4]],[0,0]),
                         [(0,0),(0,0)])


if __name__=="__main__":
    unittest.main()
