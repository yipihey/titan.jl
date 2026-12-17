"""Regression tests for matched diagnostics and the residual trace."""
from pathlib import Path
import unittest
from unittest.mock import patch

from check_cloud_krylov import inspect
from check_ir_infall import profile, select_events, surface_offsets, work


class Infall(unittest.TestCase):
    def test_two_word_surface_alignment(self):
        # All four epochs collapse to one value if we discard the low part.
        def event(*lo):
            return None,None,[dict(time_s=2.**55,time_lo_s=t) for t in lo]
        a,b=event(-1,.25),event(-.75,.125)
        self.assertEqual(surface_offsets(a,b),[[-1.125,.125],[-.875,0.]])
        self.assertEqual(surface_offsets(b,a),[[-.875,0.],[-1.125,.125]])
        self.assertEqual(surface_offsets(a,event(.25,.75)),[[-1.25,0.],[0.,.5]])
        with self.assertRaises(ValueError):
            surface_offsets(a,event(.5,.75))

    def test_shared_step_is_charged_once(self):
        rows=[dict(step=i,dt_s=2.,newton=3,gmres=4,rejected_newton=0,rejected_error=0,
                   h2_transfers=5,h2_reuses=1) for i in range(1,9)]
        events={"density_20":("logn",20,rows[2:6]),"xH2_0.5":("minus_h2",-.5,rows[:4]),
                "xH2_0.25":("minus_h2",-.25,rows[4:]),"surface":(None,None,rows[5:7])}
        self.assertEqual(list(select_events(events,False)),["density_20"])
        with self.assertRaises(ValueError):
            select_events({"density_20":events["density_20"]},True)
        with patch("check_ir_infall.records",return_value=rows):
            result=list(work(Path("."),"trial",select_events(events,True)))
        self.assertEqual([(r["first"],r["last"]) for r in result],[(1,3),(4,5),(6,7)])
        self.assertEqual(result[-1]["event"],"xH2_0.25 surface")
        self.assertEqual(sum(r["gmres"] for r in result),28)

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
