from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_column_report import STEPS, read
from cloud_prefix import valid_advance

DATA = ROOT/"docs/verification/graded-transfer/profile/columns"


class ColumnStudy(unittest.TestCase):
    def test_archived_bounds_and_ledger(self):
        rows = read(DATA/"screen.csv")
        self.assertEqual(len(rows),3*len(STEPS))
        for step in STEPS:
            block = [r for r in rows if int(r["step"])==step]
            self.assertEqual([float(r["cut"]) for r in block],[1e-6,1e-4,.01])
            for key in ("sha","column","work","net","escaped","absorbed"):
                self.assertEqual(len({r[key] for r in block}),1)
            for key in ("column_bins","population_bins","column_lines","population_lines",
                        "column_error","population_error"):
                values = [float(r[key]) for r in block]
                self.assertEqual(values,sorted(values))
            for r in block:
                self.assertTrue(0<=int(r["column_lines"])<=int(r["population_lines"])<=231)
                self.assertTrue(0<=int(r["column_bins"])<=int(r["population_bins"])<=int(r["work"]))
                self.assertTrue(0<=float(r["column_error"])<=float(r["population_error"]))
                imbalance = float(r["net"])-float(r["escaped"])-float(r["absorbed"])
                self.assertLess(abs(imbalance),1e-12*float(r["absolute_gas"]))
                self.assertLess(float(r["discrepancy"]),1e-12)
        self.assertEqual(rows[1]["population_bins"],rows[1]["work"])
        self.assertLess(float(rows[1]["cmb_error"]),float(rows[1]["spontaneous_error"]))
        self.assertEqual(int(rows[-1]["population_lines"]),0)

    def test_predictor_transfers(self):
        pins = {r["step"]:r for r in read(DATA/"screen.csv")}
        samples = read(DATA/"predictor/work.csv")
        self.assertEqual(len(samples),18)
        for step in ("1","250","399"):
            rows = [r for r in samples if r["step"]==step]
            self.assertEqual([int(r["i"]) for r in rows],list(range(1,7)))
            for r,trial in zip(rows,(False,True,False,True,True,False)):
                self.assertEqual(r["sha"],pins[step]["sha"])
                self.assertEqual(float(r["escaped"]),float(pins[step]["escaped"]))
                self.assertEqual(int(r["full"]),2 if trial else 3)
                self.assertEqual(int(r["skipped"])>0,trial)
                self.assertEqual(float(r["cut"]),1e-4 if trial else 0)
                self.assertEqual(r["fallback"],"false")
                self.assertLess(float(r["max_dp"]),1e-12)
                self.assertLess(float(r["population"]),3e-17)
                if int(r["i"])>=3:
                    self.assertEqual(float(r["compile"]),0)
                    self.assertGreater(float(r["wall"]),0)

    def test_coupled_predictor(self):
        folder = DATA/"predictor"
        inputs = read(folder/"inputs.csv")
        steps = read(folder/"steps.csv")
        calls = read(folder/"calls.csv")
        def stamp(r):
            return float(r["time"]),float(r["time_lo"])
        control,trial,restart = ([s for s in steps if s["label"]==label]
                                 for label in ("control","both","restart"))
        self.assertEqual(steps,control+trial+restart)
        self.assertEqual(list(map(stamp,control[:-1])),list(map(stamp,inputs[1:-1])))
        self.assertEqual(list(map(stamp,control)),list(map(stamp,trial)))
        for a,b in zip(control,trial,strict=True):
            for key in ("dt_used","niters","gmres","transfers","imbalance","escaped_erg"):
                self.assertEqual(a[key],b[key])
        self.assertEqual(len(restart),2)
        self.assertEqual(len(calls),sum(int(s["transfers"]) for s in steps))
        for group in (control,trial,restart):
            prev = stamp(trial[-3] if group is restart else inputs[0])
            for s in group:
                self.assertTrue(valid_advance(prev,stamp(s),float(s["dt_used"])))
                prev = stamp(s)
                self.assertTrue(0<=float(s["closure"])<=1e-6)
                work = [c for c in calls if c["step"]==s["step"] and c["label"]==s["label"]]
                self.assertEqual(len(work),int(s["transfers"]))
                for c in work:
                    self.assertGreater(int(c["full"]),0)
                    self.assertEqual(int(c["skipped"])>0,group is not control)
        for a,b in zip(restart,trial[-2:],strict=True):
            for key in ("time","time_lo","err_est","closure","imbalance","escaped_erg","held_erg"):
                self.assertEqual(a[key],b[key])
        profiles = read(folder/"profiles.csv")
        self.assertEqual(len(profiles),209)
        for p in profiles:
            for key in ("rho","T","u","x"):
                self.assertEqual(p[key],p[key+"1"])
            self.assertLess(float(p["pop"]),1.39e-17)
