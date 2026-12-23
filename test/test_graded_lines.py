"""Check physical intervals, stage closure and yield of the line predictors."""
import csv
from math import fsum, sqrt, ulp
from pathlib import Path
import unittest


ROOT = Path(__file__).resolve().parents[1]/"docs/verification/graded-transfer/options"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class LineControls(unittest.TestCase):
    def test_band_replay(self):
        folder = ROOT/"band"
        work = read(folder/"work.csv")
        stages = read(folder/"stages.csv")
        states = read(folder/"states.csv")
        labels = ["cold","second","fresh","second_fresh","control"]
        self.assertEqual([(w["step"],w["label"]) for w in work],
                         [(s,label) for s in ("493","1030") for label in labels])
        for i,(w,r,a,b) in enumerate(zip(work,states,stages[::2],stages[1::2],strict=True)):
            base = work[i//5*5]
            for key in ("dt_used","niters","transfers"):
                self.assertEqual(w[key],base[key])
            self.assertEqual(w["matched"],"true")
            self.assertEqual(int(w["gmres"]),int(a["gmres"])+int(b["gmres"]))
            for row in (a,b,r):
                self.assertEqual((row["step"],row["label"]),(w["step"],w["label"]))
            for stage in (a,b):
                self.assertLessEqual(max(float(stage[k]) for k in ("relative","thermal")),1e-6)
            self.assertLess(float(r["max_K"]),7e-11)
            self.assertLess(float(r["max_xH2"]),4.2e-15)
            if w["label"] in ("cold","control"):
                self.assertTrue(all(float(v)==0 for k,v in r.items() if k.startswith("max_")))

    def test_free_interval(self):
        self.check_interval(ROOT/"interval",309,8.27e-6,6.17e-10)

    def test_transition(self):
        self.check_interval(ROOT/"transition",350,0.00472,1.23e-6)

    def test_hot_core(self):
        folder = ROOT/"shock"
        self.check_interval(folder,1029,5.08e-8,9.45e-12)
        rows = read(folder/"steps.csv")
        for series,expected in ((rows[:4],(21,53,245)),(rows[4:8],(17,49,222))):
            self.assertEqual(tuple(sum(int(r[k]) for r in series)
                                   for k in ("transfers","niters","gmres")),expected)
        profiles = read(folder/"profiles.csv")
        self.assertLess(max(abs(float(r["rho1"])/float(r["rho"])-1) for r in profiles),8.59e-13)
        self.assertLess(max(abs(float(r["u1"])-float(r["u"])) for r in profiles),1.68e-6)
        self.assertLess(max(float(r["pop"]) for r in profiles),1.10e-12)

    def test_dense_recovery(self):
        folder = ROOT/"dense"
        self.check_interval(folder,463,1.46e-4,5.56e-8,count=6)
        rows = read(folder/"steps.csv")
        for series,expected in ((rows[:6],(31,70,541)),(rows[6:12],(25,64,499))):
            self.assertEqual(tuple(sum(int(r[k]) for r in series)
                                   for k in ("transfers","niters","gmres")),expected)

    def test_first_refresh(self):
        folder = ROOT/"shock"/"refresh"
        hashes = {r["step"]:r["hash"] for r in read(folder.parent/"inputs.csv")}
        for r in read(folder/"inputs.csv"):
            self.assertEqual(r["start"],hashes[str(int(r["step"])-1)])
            self.assertEqual(r["stop"],hashes[r["step"]])
        stages = read(folder/"stages.csv")
        self.assertEqual([(r["step"],r["point"]) for r in stages],
                         [(s,p) for s in ("1030","1033") for p in ("midpoint","endpoint")])
        for r in stages:
            self.assertEqual(r["first_thermal_zone"],"20")
            self.assertEqual(float(r["first_thermal"])>1e-6,
                             (r["step"],r["point"])==("1033","midpoint"))
            self.assertGreater(float(r["first_relative"]),1e-6)
            self.assertLessEqual(max(float(r[k]) for k in ("relative","thermal")),1e-6)
        for r in read(folder/"states.csv"):
            self.assertTrue(all(float(v)==0 for k,v in r.items() if k.startswith("max_")))

    def test_extended_transition(self):
        folder = ROOT/"extended"
        self.check_interval(folder,350,0.001023,1.087e-6,count=10)
        rows = read(folder/"steps.csv")
        for series,expected in ((rows[:10],(151,324,1964)),(rows[10:20],(114,256,1517))):
            self.assertEqual(tuple(sum(int(r[k]) for r in series)
                                   for k in ("transfers","niters","gmres")),expected)
        self.assertEqual(rows[0]["dt_used"],rows[10]["dt_used"])

    def test_fixed_schedule(self):
        folder = ROOT/"transition"
        trial = folder/"fixed"
        self.assertEqual(read(folder/"inputs.csv"),read(trial/"inputs.csv"))
        base = read(folder/"steps.csv")[:4]
        fixed = read(trial/"steps.csv")
        for r,s in zip(base,fixed,strict=True):
            self.assertEqual(s["label"],"fixed")
            for field in ("step","time","time_lo","dt_used"):
                self.assertEqual(r[field],s[field])
            self.assertTrue(0 <= float(s["closure"]) <= 1e-6)
        for field in ("transfers","niters","gmres"):
            self.assertLess(sum(int(s[field]) for s in fixed),sum(int(r[field]) for r in base))
        for r,s in zip(read(folder/"profiles.csv"),read(trial/"profiles.csv"),strict=True):
            self.assertEqual((r["k"],r["r_cm"]),(s["k"],s["r_cm"]))
            self.assertLess(abs(float(r["rho"])-float(s["rho"]))/float(r["rho"]),3.37e-8)
            for key,bound in (("T",1.93e-4),("x",2.06e-9),("u",0.00557)):
                self.assertLess(abs(float(r[key])-float(s[key])),bound)

    def test_cloud209_live(self):
        rows = read(ROOT/"cloud209/live_stages.csv")
        live = read(ROOT.parent/"profile/allocations/dense.csv")
        steps = [r for r in live if 640<=int(r["step"])<=666]
        self.assertEqual([int(r["step"]) for r in steps],list(range(640,667)))
        for s,m,e in zip(steps,rows[::2],rows[1::2],strict=True):
            self.assertEqual([(r["step"],r["stage"]) for r in (m,e)],
                             [(s["step"],"midpoint"),(s["step"],"endpoint")])
            for k in ("newton","gmres"):
                self.assertEqual(int(m[k])+int(e[k]),int(s[k]))
            self.assertEqual(int(s["h2_transfers"])+int(s["h2_reuses"]),6)
            for r in (m,e):
                self.assertEqual((r["solves"],r["predictions"]),("2","0"))
                for k in ("first_thermal","relative","thermal"):
                    self.assertTrue(0<=float(r[k])<=1e-6)

    def test_cloud209_interval(self):
        folder = ROOT/"cloud209"
        # Rounded upper bounds describe this replay only.
        self.check_interval(folder,639,6.53e-9,5.59e-13,nz=209)
        profiles = read(folder/"profiles.csv")
        self.assertLess(max(abs(float(p["hd1"])-float(p["hd"])) for p in profiles),8.96e-13)
        self.assertLess(max(float(p["pop"]) for p in profiles),5.24e-14)
        steps = read(folder/"steps.csv")
        detail = read(folder/"detail.csv")
        for s,d in zip(steps,detail,strict=True):
            self.assertEqual((s["label"],s["step"]),(d["label"],d["step"]))
            self.assertEqual((d["reject_newton"],d["reject_error"]),("0","0"))
            self.assertEqual((d["mid_solves"],d["end_solves"]),("2","2"))
            predicted = int(s["label"]!="control")
            self.assertEqual((int(d["mid_predictions"]),int(d["end_predictions"])),(0,predicted))
            self.assertEqual(int(s["transfers"])+int(s["reuses"]),6-predicted)
            self.assertEqual(float(s["closure"]),max(float(d[p+"_"+k])
                             for p in ("mid","end") for k in ("relative","thermal")))
        for a,b in zip(detail[6:8],detail[8:],strict=True):
            for k in a.keys()-{"label","bytes","gc_s"}:
                self.assertEqual(a[k],b[k])
        def total(start,key):
            return fsum(float(r[key]) for r in steps[start:start+4])
        self.assertEqual(total(0,"dt_used"),total(4,"dt_used"))
        self.assertAlmostEqual(total(0,"escaped_erg")/total(4,"escaped_erg"),1.,places=13)
        self.assertEqual([total(i,"transfers") for i in (0,4)],[21,17])

    def check_interval(self,folder,first,t_max,x_max,count=4,nz=101):
        steps = read(folder/"steps.csv")
        inputs = read(folder/"inputs.csv")
        start = inputs[0]
        self.assertEqual([int(r["step"]) for r in inputs],list(range(first,first+count+1)))
        control,both,restart = steps[:count],steps[count:-2],steps[-2:]
        for r,s in zip(control[:-1],inputs[1:-1],strict=True):
            for k in ("time","time_lo"):
                self.assertEqual(r[k],s[k])
        self.assertEqual(len(steps),2*count+2)
        for label,series in (("control",control),("both",both)):
            self.assertEqual([int(r["step"]) for r in series],list(range(first+1,first+count+1)))
            last = start
            for r in series:
                self.assertEqual(r["label"],label)
                self.assertTrue(0<=float(r["closure"])<=1e-6)
                dt = fsum(float(r[key])-float(last[key]) for key in ("time","time_lo"))
                self.assertEqual(dt,float(r["dt_used"]))
                last = r
            self.assertEqual(float(last["time_lo"]),0)
        self.assertEqual(control[-1]["time"],both[-1]["time"])
        for r,b in zip(restart,both[-2:],strict=True):
            self.assertEqual(r["label"],"restart")
            for k in ("step","time","time_lo","dt_used","err_est","niters","gmres",
                      "closure","imbalance","held_erg","escaped_erg"):
                self.assertEqual(r[k],b[k])
        profiles = read(folder/"profiles.csv")
        self.assertEqual([int(p["k"]) for p in profiles],list(range(1,nz+1)))
        self.assertLess(max(abs(float(p["T1"])-float(p["T"])) for p in profiles),t_max)
        self.assertLess(max(abs(float(p["x1"])-float(p["x"])) for p in profiles),x_max)

    def test_work_windows(self):
        data = read(ROOT/"windows.csv")
        for run,last in (("cloud101",1037),("cloud137",310)):
            first = 1
            for row in data:
                if row["run"]!=run:
                    continue
                self.assertEqual(int(row["first"]),first)
                first = int(row["last"])+1
                failed = int(row["thermal_failed"])+int(row["relative_only"])
                self.assertLessEqual(failed,int(row["classified_stages"]))
                self.assertLessEqual(int(row["classified_stages"]),2*(first-int(row["first"])))
                self.assertLessEqual(float(row["final_relative_max"]),1e-6)
                self.assertLessEqual(float(row["final_thermal_max"]),1e-6)
                if int(row["retries"])==0:
                    count = first-int(row["first"])
                    self.assertEqual(int(row["transfers"])+int(row["reuse"])+int(row["held_repeats_no_retry"]),
                                     int(row["gas_solves"])+2*count)
            self.assertEqual(first,last+1)

    def test_stages(self):
        for step in ("310","820"):
            folder = ROOT/step
            work = read(folder/"work.csv")
            states = read(folder/"states.csv")
            stages = read(folder/"stages.csv")
            self.assertEqual([w["label"] for w in work],["cold","seed","midpoint","both","control"])
            self.assertEqual(len(stages),2*len(work))
            for w,z,a,b in zip(work,states,stages[::2],stages[1::2],strict=True):
                self.assertEqual({r["step"] for r in (w,z,a,b)},{step})
                self.assertEqual({r["label"] for r in (w,z,a,b)},{w["label"]})
                self.assertEqual(w["matched"],"true")
                self.assertEqual(w["dt_used"],work[0]["dt_used"])
                self.assertEqual((a["point"],b["point"]),("midpoint","endpoint"))
                for key,target in (("newton","niters"),("gmres","gmres"),("predictions","predictions")):
                    self.assertEqual(int(a[key])+int(b[key]),int(w[target]))
                for stage in (a,b):
                    for key in ("thermal","relative"):
                        self.assertTrue(0<=float(stage[key])<=1e-6)
                for key in ("held","escaped"):
                    power = float(a[key])/sqrt(2)+(1-1/sqrt(2))*float(b[key])
                    value = float(z[key+"_erg"])
                    self.assertAlmostEqual(value,float(w["dt_used"])*power,delta=4*ulp(value))
                if w["label"] in ("cold","control"):
                    for key in ("max_rho","max_T","max_K","max_u","max_xH2","max_pop"):
                        self.assertEqual(float(z[key]),0)
            self.assertEqual(dict(states[0],label="control"),states[-1])


if __name__=="__main__":
    unittest.main()
