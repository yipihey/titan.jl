import math
import unittest

from check_hot_proposal import targets
from check_lw_retry_terms import omit_group


class HotProposal(unittest.TestCase):
    def test_refinement_retains_clock_tail(self):
        # All three grids finish within one ulp of the initial high word.
        start=(2.**47,1./1024)
        grids=[targets(start,1./256,n) for n in (1,2,4)]
        self.assertEqual(grids[2][1::2],grids[1])
        self.assertEqual(grids[1][1:],grids[0])
        self.assertEqual(grids[0],[(start[0],5./1024)])
        for dt,n in ((0.,2),(1.,3),(math.ulp(0.),4),(math.inf,1)):
            with self.subTest(dt=dt,n=n),self.assertRaises(ValueError):
                targets(start,dt,n)

    def test_omission_recomputes_maximum_across_shells(self):
        # Removing IR eliminates the first shell's defect but leaves
        # the separate gas equation in the second shell intact.
        a=dict(dt="2",acoustic="8",tol=".25",combined="true",gas="-3",
               row1="3",row2="0",row3="1",row4="0",row5="0",row6="0")
        b=dict(a,combined="false",gas="1.5",row1="10")
        result=omit_group([a,b])
        self.assertEqual(result["without_1"],1.5)
        self.assertEqual(result["without_3"],2.)
        self.assertEqual(result["without_4"],3.)


if __name__=="__main__":
    unittest.main()
