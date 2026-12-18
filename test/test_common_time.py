import unittest
from fractions import Fraction

from cloud_common_time import bracket, time, work


class CommonTime(unittest.TestCase):
    def test_subtick_bracket(self):
        # All high words are the same. A comparison of just those words
        # would return the wrong endpoint and could hide a mistimed replay.
        states = [dict(time_s=2**46,time_lo_s=lo) for lo in (0.,0.001,0.003)]
        self.assertEqual(bracket(states,time(states[1])),(1,1,0.))
        t = (time(states[1])+time(states[2]))/2
        self.assertEqual(bracket(states,t),(1,2,Fraction(1,2)))
        with self.assertRaises(ValueError):
            bracket(states,time(states[0])-Fraction(1,10**6))
        with self.assertRaises(ValueError):
            bracket(states,time(states[-1])+Fraction(1,10**6))

    def test_complete_step_accounting(self):
        states = [dict(time_s=i,time_lo_s=0.) for i in (0,1,3,4)]
        costs = [dict(step=i+1,wall_s=2,gmres=6,accepted=5,newton=3,
                      h2_transfers=5,rejected_newton=1,rejected_error=0,
                      escape=2.,imbalance=(-1.)**i) for i in range(3)]
        result = work("control","late",states,costs,1,3)
        self.assertEqual((result["first"],result["last"]),(2,3))
        self.assertEqual(result["physical_s"],3.)
        self.assertEqual(result["physical_per_wall"],0.75)
        self.assertEqual(result["other_gmres"],2)
        self.assertEqual(result["imbalance_erg"],0.)
        self.assertEqual(result["abs_erg"],2.)


if __name__=="__main__":
    unittest.main()
