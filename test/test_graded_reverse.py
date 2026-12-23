"""Check the archived molecular arithmetic against independent stage records."""
import csv
from itertools import product
import math
from pathlib import Path
import unittest

BASE = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/dissociation/core/retreat"
PAIR = BASE/"pair"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class ReverseArithmetic(unittest.TestCase):
    def test_original_inputs(self):
        end = {int(r["k"]):r for r in read(BASE/"endpoint.csv") if r["step"]=="640"}
        rows = read(PAIR/"reverse/errors.csv")
        keys = [(int(r["k"]),float(r["theta"]),r["species"]) for r in rows]
        self.assertCountEqual(keys,product(range(59,67),(.5,1.),("H2","HD")))
        for (k,t,s),r in zip(keys,rows):
            self.assertEqual(r["step"],"640")
            self.assertEqual(float(r["gap"]),0)
            if t==1:
                self.assertEqual(r["x"],r["eval_x"])
                self.assertEqual(r["T"],end[k]["T"])
                if s=="H2":
                    self.assertEqual(r["x"],end[k]["x"])
            # Isolate sensitivity to ln K with the high precision prefactor.
            diff = float(r["wide"])-float(r["exactK"])
            predicted = -float(r["reverse"])*math.expm1(float(r["log_error"]))
            scale = max(abs(float(r[c])) for c in ("wide","exactK"))
            self.assertAlmostEqual(diff,predicted,delta=8*math.ulp(scale))
        for s,count in (("H2",13),("HD",10)):
            sample = [r for r in rows if r["species"]==s]
            self.assertEqual(sum(abs(float(r["factored"]))<abs(float(r["direct"]))
                                 for r in sample),count)

    def test_conditional_residuals(self):
        central = {(r["k"],r["theta"]):r for r in read(PAIR/"neighbours.csv")
                   if r["bits"]=="256" and r["i"]==r["j"]=="0"}
        rows = read(PAIR/"reverse/rows.csv")
        keys = [((r["k"],r["theta"]),r["species"]) for r in rows]
        self.assertCountEqual(keys,product(central,("H2","HD")))
        worse = []
        for (key,s),r in zip(keys,rows):
            ref = central[key]
            for name,field in (("x","x"),("target","point_"),("original","binary_")):
                self.assertEqual(float(r[name]),float(ref[field+s]))
            if abs(float(r["factored"]))>abs(float(r["original"])):
                worse.append((key,s))
        self.assertEqual(worse,[(("61","1.0"),"HD")])
        for name,total in (("original",.0970027),("direct",.0494964),("factored",.00765744)):
            self.assertAlmostEqual(math.fsum(abs(float(r[name])) for r in rows),total,
                                   delta=0.5*10**(math.floor(math.log10(total))-5))
