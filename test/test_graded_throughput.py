import csv
from math import fsum
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_throughput import WINDOWS, YEAR, clock, check_closure
from cloud_prefix import valid_advance
from graded_iteration_scale import compare

DATA = ROOT/"docs/verification/graded-transfer/profile/throughput"


def rows_of(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


class Throughput(unittest.TestCase):
    def test_low_clock_part(self):
        early = dict(time_s="136594469935614",time_lo_s="-0.001")
        late = dict(early,time_lo_s="0.001")
        self.assertEqual(float(clock(late)-clock(early)),0.002)

    def test_both_closure_metrics(self):
        ok = dict(thermal="1e-8",relative="1e-6")
        self.assertEqual(check_closure([ok],1e-6),1e-6)
        for field in ok:
            for value in ("nan","inf","-1","1.01e-6"):
                with self.assertRaises(ValueError):
                    check_closure([ok,{**ok,field:value}],1e-6)

    def test_archived_windows(self):
        rows = rows_of("windows.csv")
        self.assertEqual(len({r["radius"] for r in rows}),1)
        for row,w in zip(rows,WINDOWS,strict=True):
            self.assertEqual(tuple(int(row[k]) for k in ("run","nz","first","last")),w)
            n = w[-1]-w[-2]+1
            self.assertEqual(sum(int(row[k]) for k in ("h2","hp","temperature","other")),n)
            self.assertEqual(int(row["stages"]),2*n)
            self.assertEqual(int(row["double"]),2*n)
            self.assertEqual(int(row["shock_samples"]),0 if w[0]==108 else n+1)
            seconds = float(row["seconds"])
            self.assertEqual(seconds/float(row["wall"]),float(row["sim_per_wall"]))
            change = float(row["mass1"])-float(row["mass0"])
            self.assertAlmostEqual(change*YEAR/seconds,float(row["rate"]))

    def test_allocation_samples(self):
        samples = rows_of("allocations.csv")
        row, = (r for r in rows_of("windows.csv") if r["run"]=="108")
        self.assertEqual([int(s["step"]) for s in samples],
                         list(range(int(row["first"]),int(row["last"])+1)))
        self.assertEqual(len({s["provenance"] for s in samples}),1)
        self.assertEqual(fsum(float(s["wall_s"]) for s in samples),float(row["wall"]))
        self.assertEqual(sum(int(s["step_allocated_bytes"]) for s in samples),25115149424)
        self.assertLess(fsum(float(s["step_gc_s"]) for s in samples)/float(row["wall"]),0.001)

    def test_iteration_branch(self):
        pins = {path:sha for sha,path in (line.split() for line in
                (DATA/"branch/prefix.sha256").read_text().splitlines())}
        saved = rows_of("branch/solver.csv")
        ledger = rows_of("branch/conservation.csv")
        replay = rows_of("branch/steps.csv")
        changes = rows_of("branch/differences.csv")
        self.assertEqual([s["label"] for s in replay],["control"]*4+["trial"]*4)
        for s,e,a,b in zip(saved,ledger,replay[:4],replay[4:],strict=True):
            self.assertEqual(a["step"],s["step"])
            self.assertEqual(b["step"],s["step"])
            self.assertEqual(e["step"],s["step"])
            self.assertEqual(a["sha"],pins[f'ck/ck_{int(s["step"]):09d}.h5'])
            self.assertEqual(a["sha"],b["sha"])
            self.assertEqual(b["exact"]=="false",any(d["step"]==s["step"] for d in changes))
            self.assertEqual(int(b["transfers"])+1,int(a["transfers"]))
            self.assertTrue(all(0<=float(r["closure"])<=1e-6 for r in (a,b)))
            for r in (a,b):
                self.assertEqual(float(r["delta_s"]),fsum([float(r["time"]),float(r["time_lo"]),
                                                           -float(s["time_s"]),-float(s["time_lo_s"])]))
            if b["exact"]=="true":
                self.assertEqual(b["imbalance"],e["imbalance"])
                self.assertEqual(b["escaped_erg"],e["h2_escaped_erg"])
        restart, = (r for r in rows_of("branch/states.csv") if r["label"]=="control")
        self.assertEqual(restart["step"],saved[-1]["step"])
        self.assertTrue(all(float(v)==0 for k,v in restart.items() if k.startswith("max_")))

    def test_low_word_difference(self):
        x = dict(rho=[1.],rho_lo=[1e-21])
        y = dict(rho=[1.],rho_lo=[0.])
        self.assertEqual(compare(x,y,"rho",1)["diff"],1e-21)
        rows = rows_of("branch/scale.csv")
        self.assertEqual(len(rows),52)
        for row in rows:
            peak,diff = float(row["peak"]),float(row["diff"])
            self.assertEqual(diff/peak,float(row["normalized"]))
            self.assertLessEqual(float(row["normalized"]),float(row["local_max"]))

    def test_interval(self):
        self.check_interval("late","control")

    def check_interval(self,folder,baseline):
        def stamp(r):
            return float(r["time"]),float(r["time_lo"])
        inputs = rows_of(folder+"/inputs.csv")
        steps = rows_of(folder+"/steps.csv")
        control,trial,restart = ([s for s in steps if s["label"]==label]
                                 for label in (baseline,"both","restart"))
        self.assertEqual(steps,control+trial+restart)
        if baseline=="control":
            self.assertEqual(list(map(stamp,control[:-1])),list(map(stamp,inputs[1:-1])))
        self.assertEqual(stamp(control[-1]),stamp(trial[-1]))
        self.assertEqual(list(map(stamp,restart)),list(map(stamp,trial[-2:])))
        for a,b in zip(restart,trial[-2:],strict=True):
            for key in ("dt_used","err_est","closure","imbalance","held_erg","escaped_erg"):
                self.assertEqual(a[key],b[key])
        for group in (control,trial,restart):
            previous = stamp(trial[-3] if group is restart else inputs[0])
            for s in group:
                self.assertTrue(valid_advance(previous,stamp(s),float(s["dt_used"])))
                self.assertTrue(0<=float(s["closure"])<=1e-6)
                previous = stamp(s)
        self.assertEqual(len(rows_of(folder+"/profiles.csv")),101)

    def test_combined_prediction(self):
        self.check_interval("hybrid","cpu")
        self.assertEqual(rows_of("late/inputs.csv"),rows_of("hybrid/inputs.csv"))
        steps = rows_of("hybrid/steps.csv")
        for work,s in zip(rows_of("hybrid/backend.csv"),steps,strict=True):
            for key in ("step","label"):
                self.assertEqual(work[key],s[key])
            gpu = s["label"]!="cpu"
            self.assertEqual(work["gpu"],str(gpu).lower())
            self.assertEqual(float(work["predictor_s"])>0,gpu)
            self.assertGreaterEqual(int(work["cpu_passes"]),int(s["transfers"]))
        original = [s for s in rows_of("late/steps.csv") if s["label"]=="both"]
        cpu = [s for s in steps if s["label"]=="cpu"]
        for a,b in zip(original,cpu,strict=True):
            for key in a.keys()-{"label","wall","compile"}:
                self.assertEqual(a[key],b[key])
        for label,n in (("cpu",24),("both",32)):
            warm = [r for r in rows_of("hybrid/backend.csv") if r["label"]==label][1:]
            self.assertEqual(sum(int(r["cpu_passes"]) for r in warm),n)
            self.assertTrue(all(r["fallbacks"]=="0" for r in warm))
        for r in rows_of("hybrid/profiles.csv"):
            self.assertLess(abs(float(r["T"])-float(r["T1"])),2.19e-10)
            self.assertLess(abs(float(r["x"])-float(r["x1"])),9.44e-15)
