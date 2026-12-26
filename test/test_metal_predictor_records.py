"""Cross-check the recorded offline Metal replay without requiring a GPU."""
import csv
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-transfer/cloud209/metal/predictor"


def records(name):
    with (DATA/(name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


class PredictorRecords(unittest.TestCase):
    def test_stationary_reference(self):
        controls = {r["step"]:r for r in records("work") if r["label"]=="control"}
        self.assertEqual(set(controls),{"399","449","480","494"})
        for step,control in controls.items():
            lo,hi = [r for r in records("reference") if r["step"]==step]
            self.assertEqual((lo["precision"],hi["precision"]),("128","256"))
            self.assertEqual(lo["sha"],hi["sha"])
            self.assertEqual(hi["sha"],control["sha"])
            for key in ("ref_coll","ref_rad","ref_tab"):
                self.assertEqual(float(lo[key]),float(hi["ref_rad"]))
                self.assertEqual(float(hi[key]),float(hi["ref_rad"]))
            self.assertLess(abs(float(hi["cpu_rad"])/float(hi["ref_rad"])-1),4e-13)
            for r in records("work"):
                if r["step"]==step:
                    self.assertEqual(r["sha"],control["sha"])
                    self.assertEqual(int(r["cpu"])+int(r["n"]),int(r["niters"]))
                    self.assertGreater(int(r["cpu"]),0)
                    self.assertLess(float(r["max_dp"]),1e-12)
            one = [r for r in records("fields") if r["step"]==step and r["label"]=="one"]
            self.assertEqual(len({r["name"] for r in one}),9)
            net, = [r for r in one if r["name"]=="Λ_net"]
            self.assertLess(float(net["shell"]),5e-17)

    def test_coupled_step(self):
        control,hybrid = records("step/work")[-2:]
        self.assertEqual((control["label"],hybrid["label"]),("control","hybrid"))
        for key in ("step","dt_used","niters","gmres","transfers","compile_s"):
            self.assertEqual(control[key],hybrid[key])
        self.assertEqual(float(hybrid["compile_s"]),0)
        a,b = records("step/controller")[-2:]
        self.assertEqual(a["dt_next"],b["dt_next"])
        self.assertEqual((a["exact"],b["exact"]),("true","false"))
        passes = [r for r in records("step/passes") if r["label"]=="hybrid"]
        self.assertEqual(len(passes),int(hybrid["transfers"]))
        for r in passes:
            self.assertEqual((r["gpu"],r["cpu"],r["fallback"]),("1","2","false"))
        for r in records("step/stages"):
            self.assertLessEqual(max(float(r[k]) for k in ("relative","thermal")),1e-6)
