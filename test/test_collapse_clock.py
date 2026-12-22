import csv
import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from collapse_clock import curvature,molecular_fraction
from graded_timestep import analyze
from refinement_cost import interval, stamp, remaining


class CollapseClock(unittest.TestCase):
    def test_low_part(self):
        t = 2.**47
        r = dict(bin=1,mode="trbdf2",dt_used=.001,from_s=t,time_s=t,target_s=t,
                 from_lo_s=0.,time_lo_s=.001,target_lo_s=.001)
        self.assertEqual(remaining(stamp(r,"from"),stamp(r,"time")),.001)
        interval([r],t,t,1,tails=(0.,.001),free_dt=.001)
        with self.assertRaises(ValueError):
            interval([dict(r,time_lo_s=0.)],t,t,1,tails=(0.,.001),free_dt=.001)

    def test_graded_replays(self):
        root = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock"
        for step in (474,488):
            rows = list(analyze(root,root/str(step)))
            self.assertEqual([r["bins"] for r in rows],[1,2,4])
            for r in rows:
                self.assertAlmostEqual(r["delta_x"],sum(r[k] for k in
                    ("advection_x","chemistry_x","mixing_x","closure_x")),places=14)

    def test_detailed_balance(self):
        self.assertEqual(molecular_fraction(0.),1.)
        for k in (1e-8,0.01,1.,100.):
            x = molecular_fraction(k)
            self.assertAlmostEqual(2*(1-x)**2/x,k)
        with self.assertRaises(ValueError):
            molecular_fraction(-1.)

    def test_moving_chemistry_peak(self):
        path = Path(__file__).resolve().parents[1]/"docs/verification/graded-transfer/profile/peaks.csv"
        with path.open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([int(r["step"]) for r in rows if r["accepted"]=="true"],list(range(702,737)))
        for r in rows:
            self.assertEqual(r["k"],"15" if int(r["step"])<734 else "16")
            self.assertEqual((r["family"],r["component"]),("T","0") if int(r["step"])<=705 else ("x","2"))
            self.assertAlmostEqual(curvature(r),float(r["value"]),places=10)
            self.assertEqual(curvature(r)<=float(r["limit"]),r["accepted"]=="true")

    def test_density_peak(self):
        self.assertEqual(curvature(dict(before=2,mid=2,after=2,rtol=.001)),0.)
        case = dict(before=4.131320327174122e-8,mid=4.3437012238004596e-8,
                    after=4.503890380218067e-8,rtol=.0003125)
        self.assertAlmostEqual(curvature(case),.8188398441092537,places=9)


if __name__=="__main__":
    unittest.main()
