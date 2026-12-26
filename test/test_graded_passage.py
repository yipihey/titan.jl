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
from graded_interval import summarize
from graded_passage import crossings

DATA = ROOT/"docs/verification/collapse-clock/front/paired"
DEPLETION = ROOT/"docs/verification/graded-transfer/options/cloud209/branch/front/passage"


class Passage(unittest.TestCase):
    def test_depletion_replay(self):
        from allocation_windows import summarize as window
        from graded_passage import stamp
        folder = DEPLETION/"replay"
        prefix = read(folder/"prefix.csv")
        control,trial = summarize(folder,prefix=prefix)
        for actual,saved in zip((control,trial),read(folder/"summary.csv"),strict=True):
            self.assertEqual(actual["label"],saved["label"])
            for key in actual.keys()-{"label"}:
                self.assertEqual(actual[key],float(saved[key]))
        self.assertEqual((control["steps"],trial["steps"]),(131,69))
        times = crossings(folder,depletion=True)
        self.assertEqual(len(times),8)
        for t,s in zip(times,read(folder/"crossings.csv"),strict=True):
            for key in t:
                self.assertEqual(t[key],s[key] if key in ("grid","field") else float(s[key]))
        for a,b in zip(times[::2],times[1::2]):
            self.assertLess(max(a["lower"],b["lower"]),min(a["upper"],b["upper"]))
        samples = {r["step"]:r for r in read(DEPLETION/"samples.csv") if r["run"]=="110"}
        for r in read(folder/"inputs.csv"):
            if r["step"] in samples:
                self.assertEqual(r["hash"],samples[r["step"]]["sha256"])
        for r in read(folder/"markers.csv"):
            if r["label"]=="archive" and r["step"] in samples:
                x = samples[r["step"]]["x"+str(int(r["face"])+1)]
                self.assertAlmostEqual(float(r["x"]),float(x),places=13)
        rows = read(folder/"steps.csv")
        detail = read(folder/"detail.csv")
        for r,s in zip(rows,detail,strict=True):
            self.assertEqual((r["label"],r["step"]),(s["label"],s["step"]))
            self.assertEqual(int(s["reject_newton"]),0)
        worker = read(folder/"worker.csv")
        for r,s in zip(worker,prefix+rows[:1],strict=True):
            self.assertEqual(r["step"],s["step"])
            self.assertEqual((float(r["time_s"]),float(r["time_lo_s"])),stamp(s))
        totals = window(worker,711,840)
        self.assertEqual(totals["h2_transfers"]+int(rows[1]["transfers"]),control["transfers"]-1)
        self.assertAlmostEqual(totals["wall_s"]+float(rows[1]["wall"]),9132.966913462)
        self.assertAlmostEqual(fsum(float(r["wall"]) for r in rows[2:]),5205.541639666)
        self.assertEqual(sum(int(r["reject_error"]) for r in detail[2:]),6)
        self.assertEqual(sum(int(r["bytes"]) for r in detail[2:]),63372977472)

    def test_common_volume_depletion(self):
        from graded_depletion import abundance,compare as depletion
        from compare_cloud_forces import R_SUN
        from math import isclose
        state = dict(r=[0.,1.,2.],rho=[7.,1.],Y_nuc_1=[.75,.5],
                     Y_nuc_2=[0.,.125],x_chem_2=[.1,.5])
        self.assertAlmostEqual(abundance(state,1,2),.3)
        state["rho"][1] = 0
        with self.assertRaises(ValueError):
            abundance(state,1,2)
        groups = []
        for run,n,first,last in ((107,1,680,750),(110,2,719,872)):
            rows = [dict(r,step=int(r["step"]),k=int(r["k"]),shock_face=int(r["shock_face"]),
                         **{k:float(r[k]) for k in ("elapsed","dt","r0","r1","r2","mass","x30","x31")})
                    for r in read(DEPLETION/"samples.csv") if int(r["run"])==run]
            self.assertEqual([r["step"] for r in rows],list(range(first,last+1)))
            for i,r in enumerate(rows):
                self.assertTrue(isclose(r["elapsed"],fsum(s["dt"] for s in rows[1:i+1]),rel_tol=1e-14))
                self.assertRegex(r["sha256"],"^[a-f0-9]{64}$")
                for j in range(3):
                    if r["shock_face"]==(29+j)*n+1:
                        self.assertEqual(float(r["shock"]),r[f"r{j}"]/R_SUN)
            groups.append(rows)
        for result,stored in zip(depletion(groups),numeric(DEPLETION/"passage.csv"),strict=True):
            self.assertEqual({k:float(v) for k,v in result.items()},stored)
            self.assertLess(result["lower"],result["seconds"])
            self.assertLess(result["seconds"],result["upper"])
            self.assertEqual(result["h2"],result["adjacent"])
        groups[0][0]["r1"] *= 2
        with self.assertRaises(ValueError):
            list(depletion(groups))

    def test_fine_passage(self):
        folder = DATA/"fine-passage"
        summary = list(summarize(folder,prefix=read(folder/"prefix.csv")))
        self.assertEqual([r["steps"] for r in summary],[137,72])
        for r,s in zip(summary,read(folder/"summary.csv"),strict=True):
            self.assertEqual(r["label"],s["label"])
            for key in r.keys()-{"label"}:
                self.assertEqual(r[key],float(s[key]))
        prior = {(r["step"],r["face"]):r for r in read(DATA/"fine/samples.csv")}
        for r in read(folder/"markers.csv"):
            if r["label"]!="loose" and int(r["step"])<837:
                for key in ("r","outer","sonic","x"):
                    self.assertEqual(float(r[key]),float(prior[r["step"],r["face"]][key]))
        times = crossings(folder)
        for r,s in zip(times,read(folder/"crossings.csv"),strict=True):
            self.assertEqual((r["grid"],r["field"]),(s["grid"],s["field"]))
            for key in ("level","first","last","lower","seconds","upper"):
                self.assertEqual(r[key],float(s[key]))
        for a,b in zip(times[::2],times[1::2]):
            self.assertLess(max(a["lower"],b["lower"]),min(a["upper"],b["upper"]))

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
        results = list(summarize(DATA/"interval"))
        self.assertEqual([r["transfers"] for r in results],[36,26,77])
        shells = read(DATA/"interval/differences.csv")
        for row in results:
            self.assertAlmostEqual(row["seconds"],1392.1960561070196)
            self.assertGreaterEqual(row["unsigned"],abs(row["drift"]))
            self.assertLess(row["coupling"],row["unsigned"])
        for label in ("loose","tight"):
            zones = [r for r in shells if r["label"]==label]
            self.assertEqual([int(r["k"]) for r in zones],list(range(1,102)))
            self.assertTrue(all(abs(float(r["x"]))<=float(r["species"]) for r in zones))

    def test_full_passage(self):
        folder = DATA/"passage"
        results = list(summarize(folder))
        for r,s in zip(results,read(folder/"summary.csv"),strict=True):
            self.assertEqual(r["label"],s["label"])
            for key in r.keys()-{"label"}:
                self.assertEqual(r[key],float(s[key]))
        self.assertEqual([r["steps"] for r in results],[57,30,112])
        self.assertEqual([r["transfers"] for r in results],[286,151,567])
        data = read(folder/"differences.csv")
        self.assertEqual(len(data),202)
        for a,b in zip(data[:101],data[101:],strict=True):
            self.assertEqual((a["label"],b["label"]),("loose","tight"))
            self.assertEqual((a["r_cm"],a["k"]),(b["r_cm"],b["k"]))
        for key,peak in (("rho",0.00062205444),("T",0.00020595711),("x",0.00009671660)):
            diff = max(abs(float(a[key])-float(b[key])) for a,b in zip(data[:101],data[101:]))
            self.assertAlmostEqual(diff,peak,places=10)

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
