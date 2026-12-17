import unittest
from check_hot_closure import verify_corrections


class ClosureTest(unittest.TestCase):
    def test_recheck(self):
        row=dict(theta=.5,dt=1,iteration=2,count=33,change=5.e-8,dmax=9.e-7,
                 tol=1.e-6,tr=1.e-12,merit=1.e-9,cap=10*1.e-6,same="true",
                 start=1.e29,proposed=1.e28,accepted="true")
        def check(**change):
            return list(verify_corrections([{**row,**change}],row["tol"]))[0]
        self.assertTrue(check()["accepted"])
        self.assertFalse(check(accepted="false",proposed=2.e29)["accepted"])
        for change in (dict(count=0),dict(change=2.e-7),dict(merit=1.e-3),dict(tr=2.e-5),
                       dict(merit=float("nan")),dict(same="false"),dict(proposed=1.e29),
                       dict(tol=1.e-5),dict(cap=1.e-4)):
            self.assertRaises(ValueError,check,**change)


if __name__=="__main__":
    unittest.main()
