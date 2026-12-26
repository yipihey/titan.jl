"""Validate the coupled chemistry comparison against the original step 640."""
import csv
import math
from pathlib import Path
import tomllib
import unittest

PAIR = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/dissociation/core/retreat/pair"
DATA = PAIR/"reverse/step"


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class ReverseStep(unittest.TestCase):
    def test_warm_comparison(self):
        def warm(mode,name):
            return [r for r in rows(DATA/mode/(name+".csv")) if r["label"]==mode]

        a, = warm("control","work")
        b, = warm("factored","work")
        for key in ("niters","gmres","transfers","reuses","predictions","dt_used"):
            self.assertEqual(a[key],b[key])
        for mode in ("control","factored"):
            work, = warm(mode,"work")
            stages = warm(mode,"stages")
            self.assertEqual([r["point"] for r in stages],["midpoint","endpoint"])
            for source,total in (("newton","niters"),("gmres","gmres")):
                self.assertEqual(sum(int(r[source]) for r in stages),int(work[total]))
            self.assertEqual(float(work["compile_s"]),0)
        # Verify the rounded differences reported for the archived experiment.
        trial, = warm("factored","states")
        self.assertEqual(format(float(trial["max_K"]),".3g"),"3.48e-11")
        self.assertEqual(format(float(trial["max_xH2"]),".3g"),"5.05e-15")
        ctrl, = warm("factored","controller")
        self.assertEqual(format(float(ctrl["max_HD"]),".3g"),"5.86e-15")

    def test_reference(self):
        pins = tomllib.loads((PAIR/"archive.toml").read_text())
        for mode in ("control","factored"):
            inputs = rows(DATA/mode/"inputs.csv")
            self.assertEqual([(int(r["step"]),r["sha"]) for r in inputs],
                             [(639,pins["initial"]),(640,pins["endpoint"])])
        ref, = rows(PAIR/"substeps.csv")
        for name,fields in (("work",("niters","gmres","dt_used")),
                            ("states",("escaped_erg","imbalance","err_est"))):
            for row in rows(DATA/"control"/(name+".csv")):
                for field in fields:
                    self.assertEqual(row[field],ref[field])
                for field in row:
                    if field.startswith("max_"):
                        self.assertEqual(float(row[field]),0)
        for row in rows(DATA/"control/controller.csv"):
            self.assertEqual(row["dt_next"],ref["next_s"])
            self.assertEqual(float(row["max_HD"]),0)

    def test_repeats(self):
        ref, = rows(PAIR/"substeps.csv")
        for mode,cold in (("control","cold"),("factored","warmup")):
            for name in ("work","states","controller","stages"):
                data = rows(DATA/mode/(name+".csv"))
                n = 2 if name=="stages" else 1
                self.assertEqual([r.pop("label") for r in data],[cold]*n+[mode]*n)
                for r in data:
                    if name=="work":
                        self.assertEqual(r["matched"],"true")
                        self.assertEqual(r["dt_used"],ref["dt_used"])
                        for k in ("wall_s","compile_s","bytes"):
                            self.assertGreaterEqual(float(r.pop(k)),0)
                    elif name=="controller":
                        self.assertEqual((r["rejected_newton"],r["rejected_error"]),("0","0"))
                    elif name=="stages":
                        for field in ("thermal","relative"):
                            self.assertLessEqual(abs(float(r[field])),1e-6)
                    for k,v in r.items():
                        if k not in ("matched","point"):
                            self.assertTrue(math.isfinite(float(v)))
                self.assertEqual(data[:n],data[n:])
