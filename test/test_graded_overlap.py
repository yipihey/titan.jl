import sys
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_overlap import coverage
from graded_emission import region


class Overlap(unittest.TestCase):
    def test_integrated_profile(self):
        grid = [0,1,2,4,8]
        self.assertEqual(region([2,-3,4,-1],grid,2),
                         dict(inner_fraction=.5,half_shell=2,left_cm=1,right_cm=2,shell90=3))
        self.assertIsNone(region([0]*4,grid,2)["shell90"])
        with self.assertRaises(ValueError):
            region([1]*4,[0,1,1,4,8],2)

    def test_sign_changes(self):
        rows = [dict(shell=1,base=2,fine=1),dict(shell=2,base=-2,fine=-1),
                dict(shell=3,base=4,fine=2)]
        self.assertEqual(coverage(rows,2,3),dict(base_fraction=.5,fine_fraction=.5,
                                                 full_L1=.5,inner_L1=.5))
        rows[0]["base"]=0
        self.assertIsNone(coverage(rows,1,3)["inner_L1"])
        with self.assertRaises(ValueError):
            coverage(rows[::-1],2,3)
        rows[1]["fine"]=float("nan")
        with self.assertRaises(ValueError):
            coverage(rows,2,3)


if __name__=="__main__":
    unittest.main()
