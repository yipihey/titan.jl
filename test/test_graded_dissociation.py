import csv
from math import fsum, ulp
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_dissociation import common_budget
from graded_ledger import read

DATA = ROOT/"docs/verification/graded-start/dissociation"


class Dissociation(unittest.TestCase):
    def test_conditional_rate_resolution(self):
        flips = []
        for grid,count in (("coarse",1),("fine",2)):
            folder = DATA/"core"/grid
            with (folder/"channels.csv").open() as f:
                rates = list(csv.DictReader(f))
            with (folder/"roots.csv").open() as f:
                roots = list(csv.DictReader(f))
            with (folder/"ulp.csv").open() as f:
                checkpoints = {(r["step"],r["k"]):r["sha"] for r in csv.DictReader(f)}
            self.assertEqual(len(rates),12*count)
            self.assertEqual(len(roots),8*count)
            for a,b,c,p,q in zip(rates[::3],rates[1::3],rates[2::3],roots[::2],roots[1::2],strict=True):
                self.assertEqual(a["sha"],checkpoints[a["step"],a["k"]])
                self.assertEqual([r["bits"] for r in (a,b,c,p,q)],["53","128","256","128","256"])
                self.assertEqual(b | {"bits":"256"},c)
                self.assertEqual(p | {"bits":"256","remainder":q["remainder"]},q)
                if float(a["net"])*float(c["net"])<0:
                    flips.append((int(a["step"]),int(a["k"])))
                if float(q["target"])==0:
                    continue
                row, = [r for r in read(folder/"front.csv") if r["step"]==int(q["step"])
                        and r["k"]==int(q["k"]) and r["bins"]==1]
                needed = fsum((row["final_g"]*row["final_x"],-row["initial_g"]*row["initial_x"],
                               -row["adv_g"],-row["mix_g"]))/row["dt"]
                target = needed*float(c["nH"])/(2*float(c["mass"]))
                self.assertEqual(target,float(q["target"]))
                slope = (float(q["right"])-float(q["left"]))/2
                self.assertAlmostEqual(target/slope,float(q["difference_ulps"]),delta=1e-16)
                self.assertEqual(q["same_float"],"true")
                self.assertGreater(float(q["lower_T"])*float(q["upper_T"]),0)
        self.assertEqual(flips,[(573,1),(636,1)])

    def test_rate_precision(self):
        folder = DATA/"core"
        for name,nz,count in (("coarse",101,1),("fine",137,2)):
            with (folder/name/"ulp.csv").open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows),4*3*count)
            for n in (19,20,21,22):
                with ((DATA if n<21 else folder)/f"inputs{n}.csv").open() as f:
                    pin, = [r for r in csv.DictReader(f) if int(r["nz"])==nz]
                sample = [r for r in rows if r["step"]==pin["right"]]
                self.assertEqual({r["sha"] for r in sample},{pin["right_sha"]})
                self.assertEqual({(int(r["k"]),r["field"]) for r in sample},
                                 {(k,x) for k in range(1,count+1) for x in ("xH2","xHp","T")})
            for row in read(folder/name/"front.csv"):
                if row["bins"]!=1 or row["k"]>count:
                    continue
                temp, = [r for r in sample if int(r["k"])==row["k"] and r["field"]=="T"]
                self.assertEqual(float(temp["v"]),row["final_T"])
                self.assertEqual(float(temp["base"]),row["end_chem_g_s"])
                if row["k"]==1:
                    self.assertLess(float(temp["lower"])*float(temp["upper"]),0)

    def test_hot_core_stage_closure(self):
        folder = DATA/"core"
        saved = read(folder/"budget.csv")
        for label,nz,step in (("coarse",101,638),("fine",137,636)):
            rows = list(common_budget(folder/label,nz,step=step,first=1,last=18,include_stages=True))
            self.assertEqual(rows,[r for r in saved if r["nz"]==nz])
            for r in rows:
                self.assertAlmostEqual(r["tr_x"]+r["bdf_x"],r["chemistry_x"],delta=3e-15)
                # Include the gas mass gap when normalizing m*x to x.
                closure = r["residual_x"]-r["x0"]*r["mass_gap_g"]/r["m1"]
                self.assertAlmostEqual(closure,r["closure_x"],delta=3e-15)
            centre = [r for r in rows if r["shell"]==1]
            self.assertEqual([r["bins"] for r in centre],[1,2,4])
            self.assertTrue(all(r["delta_x"]<0 for r in centre))
            self.assertLess(centre[0]["chemistry_x"]*centre[1]["chemistry_x"],0)
            self.assertLess(abs(centre[2]["x1"]-centre[1]["x1"]),
                            abs(centre[1]["x1"]-centre[0]["x1"])/3)

    def test_crossings(self):
        with (DATA.parent/"net19-matched.csv").open() as f:
            saved = list(csv.DictReader(f))
        for n,peak,norm in ((19,24,0.14701400910955584),(20,20,0.25581130260510254)):
            rows = read(DATA/f"profile{n}.csv")
            self.assertEqual([r["shell"] for r in rows],list(range(1,102)))
            for r,prior in zip(rows,saved,strict=True):
                self.assertEqual(float(prior["r_cm"]),r["r_cm"])
                if n==19:
                    self.assertEqual((float(prior["base"]),float(prior["fine"])),(r["R0"],r["R1"]))
                self.assertAlmostEqual(r["R1"]-r["R0"],r["mass_term"]+r["specific_term"],
                                       delta=6*ulp(abs(r["R1"])+abs(r["R0"])))
            for grid in ("R0","R1"):
                self.assertEqual(min(rows,key=lambda r:r[grid])["shell"],peak)
            self.assertAlmostEqual(fsum(abs(r["R1"]-r["R0"]) for r in rows)/
                                   fsum(abs(r["R0"]) for r in rows),norm,places=14)

    def test_stage_budgets(self):
        saved = read(DATA/"budget.csv")
        for label,nz in (("coarse",101),("fine",137)):
            rows = list(common_budget(DATA/label,nz))
            self.assertEqual(rows,[r for r in saved if r["nz"]==nz])
            rates = []
            for n in (1,2,4):
                group = [r for r in rows if r["bins"]==n]
                self.assertEqual([r["shell"] for r in group],list(range(17,31)))
                for r in group:
                    self.assertEqual(r["mixing_x"],0.)
                    expected = fsum(r[k] for k in ("chemistry_x","advection_x","mixing_x","closure_x"))
                    self.assertAlmostEqual(expected,r["delta_x"],delta=5e-16)
                rates.append(fsum(r["chemistry_x"]*r["m1"]/r["dt"] for r in group))
                if n>1:
                    err = max(abs(x["x1"]-y["x1"]) for x,y in zip(group,previous,strict=True))
                    if n==4:
                        self.assertLess(err,first_err/3)
                    else:
                        first_err = err
                previous = group
            self.assertLess((max(rates)-min(rates))/abs(rates[0]),2e-4)


if __name__=="__main__":
    unittest.main()
