"""Check two-stage chemistry against independent shell and clock records."""
from math import fsum, ulp
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from central_h2_budget import B, C2, GAMMA
from graded_ledger import read
from graded_front import budgets

DATA = ROOT/"docs/verification/graded-start/dissociation/core"


class Increment(unittest.TestCase):
    def test_joint_exchange(self):
        for grid,width in (("coarse",1),("fine",2)):
            directory = DATA/grid
            joint = read(directory/"joint.csv")
            scalar = read(directory/"increments.csv")[1::2]
            front = [r for r in read(directory/"front.csv") if r["k"]<=width]
            previous = {}
            self.assertEqual(len(joint),28*width)
            for r,s,a,b,c,d in zip(front,scalar,*(joint[i::4] for i in range(4)),strict=True):
                self.assertEqual([(t["bits"],t["scale"]) for t in (a,b,c,d)],
                                 [(128,1),(256,1),(53,1),(53,.5)])
                for t in (a,b,c,d):
                    for key in ("step","bins","bin","k"):
                        self.assertEqual(t[key],r[key])
                if b["bin"]>1:
                    self.assertEqual(previous[b["k"]],b["initial_HD"])
                previous[b["k"]] = b["saved_HD"]
                for key in ("tr_H2","end_H2","tr_HD","end_HD","chem_H2","chem_HD"):
                    self.assertEqual(a[key],b[key])
                    for row in (c,d):
                        self.assertAlmostEqual(row[key],b[key],delta=1e-14)
                self.assertAlmostEqual(s["chem_x"],b["chem_H2"],delta=2*ulp(s["chem_x"]))
                for species in ("H2","HD"):
                    expected = (1+B)*s["mg"]/s["m1"]*b["tr_"+species]+b["end_"+species]
                    self.assertAlmostEqual(expected,b["chem_"+species],delta=4*ulp(expected))
                flux = r["dt"]*(GAMMA*(1+B)*b["tr_hd_flux"]+C2*b["end_hd_flux"])
                gap = fsum((b["HD"],-s["m0"]*b["initial_HD"]/s["m1"],
                            -flux/s["m1"],-b["chem_HD"]))
                self.assertLess(abs(gap),5*ulp(b["HD"]))

    def test_conditional_stages(self):
        for grid,width in (("coarse",1),("fine",2)):
            directory = DATA/grid
            list(budgets(directory))
            front = [r for r in read(directory/"front.csv") if r["k"]<=width]
            big = read(directory/"increments.csv")
            linear = read(directory/"linear.csv")
            self.assertEqual(len(front),7*width)
            amounts = {n:[] for n in (1,2,4)}
            for raw,a,b,c,d in zip(front,big[::2],big[1::2],linear[::2],linear[1::2],strict=True):
                for row in (a,b,c,d):
                    for key in ("step","bins","bin","k"):
                        self.assertEqual(raw[key],row[key])
                self.assertEqual((a["bits"],b["bits"],c["scale"],d["scale"]),(128,256,1,.5))
                for key in b.keys()-{"bits","tr_error","end_error","gap"}:
                    self.assertEqual(a[key],b[key])
                for key,ref in (("m0","initial_g"),("x0","initial_x"),("m1","final_g"),("original","final_x")):
                    self.assertEqual(b[key],raw[ref])
                transport = (raw["adv_g"]+raw["mix_g"])/b["m1"]
                self.assertAlmostEqual(b["flux_x"],transport,delta=8*ulp(abs(transport)))
                gap = fsum((b["x"],-b["m0"]*b["x0"]/b["m1"],-transport,-b["chem_x"]))
                self.assertLess(abs(gap),5*ulp(b["x"]))
                amounts[b["bins"]].append(b["chem_x"]*b["m1"])
                for row in (c,d):
                    for stage,h,m in (("tr",GAMMA,b["mg"]),("end",C2,b["m1"])):
                        src = raw["dt"]*h*raw[stage+"_chem_g_s"]/m
                        self.assertAlmostEqual(row[stage+"_raw"],src,delta=4*ulp(src))
                        self.assertAlmostEqual(row[stage+"_q"],b[stage+"_q"],delta=1e-14)
                    expected = (1+B)*row["tr_q"]*b["mg"]/b["m1"]+row["end_q"]
                    self.assertAlmostEqual(row["chem_x"],expected,delta=4*ulp(expected))
            totals = [fsum(v) for v in amounts.values()]
            self.assertTrue(all(v<0 for v in totals))
            self.assertLess(abs(totals[2]-totals[1]),abs(totals[1]-totals[0])/3)


if __name__=="__main__":
    unittest.main()
