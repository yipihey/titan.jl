"""Check the external proposal separately from Titan's saved controller."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from compare_cloud_window import collapse_limit
from compare_projection_window import timestep_variation
from refinement_cost import check_proposals


class CollapseTest(unittest.TestCase):
    # Run 63 step 243. Error estimates in this experiment use the same
    # unweighted Float64 curvature as the original solver.
    settings = dict(dt_min=1.,dt_max=1.e12,dterr_rtol=.005)
    step = dict(step=243,dt_s=7760819.517199475,mode="trbdf2",err_est=1.1510775907433841)
    before,mid,after = 2.4736711058633487e-9,3.032561154772459e-9,3.563397042771788e-9

    def test_prediction(self):
        limit=self.step["dt_s"]*math.sqrt(self.before/self.after)*(.9/math.sqrt(self.step["err_est"]))
        row=dict(step=243,before=self.before,after=self.after,mid=self.mid,core=self.step["err_est"],limit=limit)
        def check(trace=row,step=self.step):
            return collapse_limit(trace,step,self.before,self.after,self.settings)
        self.assertEqual(check(),limit)
        self.assertLess(limit,6511502.129961587)
        for key in row:
            with self.subTest(key=key),self.assertRaises(ValueError):
                check(row|{key:2*row[key]})
        self.assertEqual(check(row|dict(limit=math.inf),self.step|dict(err_est=1.18)),math.inf)
        self.assertEqual(check(row|dict(limit=math.inf,core=math.nan,mid=math.nan),
                               self.step|dict(mode="be_fallback")),math.inf)

    def test_forced_target(self):
        row=dict(dt_s=5.,cap_s=5.,proposal_s=10.,rejected_newton=0,rejected_error=0,newton=3)
        path=[row,dict(row,dt_s=6.,cap_s=6.),dict(row,dt_s=1.,cap_s=1.,rejected_error=1)]
        v=timestep_variation(10.,path,limits=[5.,6.,7.])
        self.assertEqual((v["free_steps"],v["reversals"],v["largest_drop"]),(2,1,.5))
        self.assertEqual((v["landing_rejections"],v["accepted_newton"]),(1,9))
        self.assertEqual(timestep_variation(10.,path)["free_steps"],0)
        with self.assertRaises(ValueError):
            timestep_variation(10.,path,limits=[5.])

    def test_external_cap(self):
        row=dict(dt_used=6.,from_s=1.,target_s=21.,cap_s=6.,proposal_s=10.,time_lo_s=0.,
                 bins=0,rejected_newton=0,rejected_error=0,next_s=8.)
        def check(r,limit):
            return check_proposals([r],10.,8.,(0,0),self.settings,free=True,external_cap=limit)
        self.assertEqual(check(row,6.),0)
        with self.assertRaises(ValueError):
            check(row,math.inf)
        with self.assertRaises(ValueError):
            check(row|dict(proposal_s=6.),6.)
        # The proposed cap would leave half the minimum timestep.
        self.assertEqual(check(row|dict(target_s=7.5,cap_s=3.25,dt_used=3.25),6.),1)


if __name__=="__main__":
    unittest.main()
