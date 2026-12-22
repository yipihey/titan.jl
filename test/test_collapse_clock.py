import csv
import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from collapse_clock import curvature,molecular_fraction
from graded_timestep import analyze
from graded_front import budgets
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
        self.assertEqual([int(r["step"]) for r in rows if r["accepted"]=="true"],list(range(702,776)))
        folder = path.parents[2]/"collapse-clock/front"
        with (folder/"track.csv").open() as f:
            track = {r["step"]:r for r in csv.DictReader(f)}
        self.assertEqual(sum(r["shell"]==r["jump_face"]==r["sonic_face"] for r in track.values()),64)
        for r in rows:
            self.assertEqual(r["k"],"15" if int(r["step"])<734 else "16")
            if r["accepted"]=="true":
                t = track[r["step"]]
                self.assertEqual(t["shell"],r["k"])
                self.assertEqual(t["peak"],{("T","0"):"T",("x","2"):"xH2",("x","1"):"xHp"}[r["family"],r["component"]])
                self.assertEqual(float(t["jump"]),float(t["x_out"])-float(t["x_in"]))
            self.assertAlmostEqual(curvature(r),float(r["value"]),places=10)
            self.assertEqual(curvature(r)<=float(r["limit"]),r["accepted"]=="true")

    def test_front_refinement(self):
        root = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock/front"
        rows = list(budgets(root))
        self.assertEqual(len(rows),24)
        for r in rows:
            self.assertAlmostEqual(r["inferred_x"],r["chemistry_x"]+r["closure_x"],places=14)
        with (root/"sensitivity.csv").open() as f:
            probes = list(csv.DictReader(f))
        for p in probes:
            r, = [r for r in rows if r["bins"]==1 and r["k"]==int(p["k"])]
            self.assertEqual(float(p["x"]),r[{"T":"T","xH2":"x"}[p["field"]]])
        inner = [r for r in rows if r["k"]==12]
        self.assertLess(inner[0]["chemistry_x"]*inner[-1]["chemistry_x"],0)
        self.assertTrue(all(r["inferred_x"]>0 for r in inner))

    def test_density_peak(self):
        self.assertEqual(curvature(dict(before=2,mid=2,after=2,rtol=.001)),0.)
        case = dict(before=4.131320327174122e-8,mid=4.3437012238004596e-8,
                    after=4.503890380218067e-8,rtol=.0003125)
        self.assertAlmostEqual(curvature(case),.8188398441092537,places=9)


if __name__=="__main__":
    unittest.main()
