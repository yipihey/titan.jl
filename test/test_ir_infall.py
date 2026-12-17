"""Regression tests for matched diagnostics and the residual trace."""
import unittest

from check_cloud_krylov import inspect
from check_ir_infall import profile


class Infall(unittest.TestCase):
    def test_profile(self):
        # Choose dyadic interpolation weights for exact polynomial reproduction.
        rows=[dict(T=[x*x,2*x],E_1=[2.],ir_lo=[x/16]) for x in (-3,-1,1)]
        self.assertEqual(profile(rows,[-3,-1,1],"T"),[0.,0.])
        self.assertEqual(profile(rows[-2:],[-1,1],"E_1"),[2.])
        with self.assertRaises(ValueError):
            profile(rows[-2:],[1,2],"T")

    def test_residual(self):
        call=dict(step=490,id=1,k=1,estimate=1e-5)
        row=dict(step=490,id=1,k=0,relative=1,norm2=1,peak="F2",location=31,
                 fraction=.4,family="F1",share=.6,F1=.6,F2=.4)
        second=dict(row,k=1,relative=1e-5)
        self.assertEqual(inspect(call,[row,second]),["F1","F2"])
        for values in (dict(id=2),dict(step=491),dict(relative=2),dict(fraction=.5),
                       dict(norm2=0),dict(k=2),dict(F1=.5),dict(family="F2")):
            with self.assertRaises(ValueError):
                inspect(call,[row,dict(second,**values)])
        with self.assertRaises(ValueError):
            inspect(call,[second])


if __name__=="__main__":
    unittest.main()
