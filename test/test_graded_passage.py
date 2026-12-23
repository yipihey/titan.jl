"""Cross-check front markers, work and physical clocks on both grids."""
from math import fsum
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_front import compare, read
from graded_crossing import compare as compare_faces, crossing
from graded_ledger import read as numeric

DATA = ROOT/"docs/verification/collapse-clock/front/paired"


class Passage(unittest.TestCase):
    def test_common_faces(self):
        grids = [numeric(DATA/name/"samples.csv") for name in ("coarse","fine")]
        result = list(compare_faces(*grids))
        self.assertEqual(len(result),8)
        for r,s in zip(result,read(DATA/"crossings.csv"),strict=True):
            self.assertEqual(r["grid"],s["grid"])
            for key in ("first","last","seconds","lower","upper"):
                self.assertAlmostEqual(r[key],float(s[key]))
            self.assertLess(r["lower"],r["seconds"])
            self.assertLess(r["seconds"],r["upper"])
        for a,b in zip(result[::2],result[1::2]):
            self.assertLess(a["upper"],b["lower"])
        grids[1][0]["r"] += 0.01
        with self.assertRaises(ValueError):
            list(compare_faces(*grids))

    def test_recrossing(self):
        rows = [dict(step=i,elapsed=i,x=x) for i,x in enumerate([3.,-1.,1.,-3.])]
        self.assertEqual(crossing(rows[:2],"x",0.)[-1],0.75)
        with self.assertRaises(ValueError):
            crossing(rows,"x",0.)

    def test_common_time(self):
        runs = read(DATA/"interval/steps.csv")
        inputs = read(DATA/"interval/inputs.csv")
        shells = read(DATA/"interval/differences.csv")
        start = inputs[0]
        end = next(r for r in reversed(runs) if r["label"]=="control")
        for label in ("control","loose","tight"):
            rows = [r for r in runs if r["label"]==label]
            if label=="control":
                for r,s in zip(rows[:-1],inputs[1:-1],strict=True):
                    for key in ("step","time","time_lo"):
                        self.assertEqual(r[key],s[key])
            else:
                zones = [r for r in shells if r["label"]==label]
                self.assertEqual([int(r["k"]) for r in zones],list(range(1,102)))
                self.assertTrue(all(abs(float(r["x"]))<=float(r["species"]) for r in zones))
            self.assertEqual(rows[-1]["time"],end["time"])
            self.assertEqual(float(rows[-1]["time_lo"]),0.)
            self.assertLessEqual(max(float(r["closure"]) for r in rows),1e-6)
            dt = fsum((float(end["time"]),-float(start["time"]),-float(start["time_lo"])))
            self.assertAlmostEqual(fsum(float(r["dt_used"]) for r in rows),dt,places=10)

    def test_motion(self):
        for name,multiple,matched,elapsed,sweeps in (
                ("coarse",1,127,24389.867,270),("fine",2,130,39798.003,400)):
            folder = DATA/name
            track,peaks,work = (read(folder/f) for f in ("track.csv","step_errors.csv","work.csv"))
            simultaneous = 0
            for i,t,p,w in zip(range(661,858),track,peaks,work,strict=True):
                self.assertEqual((t["step"],p["step"],w["step"]),(str(i),)*3)
                self.assertEqual(float(t["dt"]),float(w["dt_s"]))
                self.assertEqual(p["dt_s"],w["dt_s"])
                self.assertEqual(float(t["jump"]),float(t["x_out"])-float(t["x_in"]))
                self.assertEqual(int(t["shell"]),int(p["k"])-(p["family"] in ("w","u")))
                if p["family"]=="x" and p["component"]=="2":
                    self.assertEqual(t["peak"],"xH2")
                    if t["shell"]==t["jump_face"]:
                        self.assertEqual(float(t["x_in"]),float(p["after"]))
                        simultaneous += 1
            self.assertEqual(simultaneous,matched)
            a,b = [next(i for i,r in enumerate(track) if int(r["sonic_face"])==j*multiple)
                   for j in (16,17)]
            crossing = work[a+1:b+1]
            self.assertAlmostEqual(fsum(float(r["dt_s"]) for r in crossing),elapsed,places=3)
            self.assertEqual(sum(int(r["h2_transfers"]) for r in crossing),sweeps)

    def test_controller(self):
        for name,k in (("coarse",16),("fine",32)):
            folder = DATA/name
            peaks = folder/"step_errors.csv"
            rows = list(compare(folder,peaks))
            for r,s in zip(rows,read(folder/"comparison.csv"),strict=True):
                self.assertEqual(r["k"],k)
                for field,value in r.items():
                    self.assertAlmostEqual(value,float(s[field]),places=11)
            p, = (p for p in read(peaks) if int(p["step"])==rows[0]["step"])
            self.assertAlmostEqual(rows[0]["original_curvature"],float(p["value"]),places=11)
