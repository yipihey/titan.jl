import csv
import sys
import unittest
from math import exp,frexp,log
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_overlap import coverage
from graded_emission import region,signed_regions,CHANNELS
from graded_exchange import check,read


class Overlap(unittest.TestCase):
    def test_dense_chemical_profile(self):
        root = Path(__file__).resolve().parents[1]/"docs/verification/graded-start"
        with (root/"overlap.csv").open() as f:
            totals = {r["match"]:float(r["full_L1"]) for r in csv.DictReader(f)
                      if r["logn"]=="19" and r["field"]=="net_molecules_s"}
        for name,peak in (("matched",25),("moments",21)):
            with (root/f"net19-{name}.csv").open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(coverage(rows)["full_L1"],totals[name])
            for field in (("fine",) if name=="matched" else ("fine","earlier_fit","later_fit")):
                diff = [abs(float(r[field])-float(r["base"])) for r in rows]
                self.assertEqual(diff.index(max(diff))+1,peak)
                self.assertGreater(sum(diff[17:29])/sum(diff),0.72)
                if name=="moments":
                    self.assertAlmostEqual(sum(diff)/sum(abs(float(r["base"])) for r in rows),
                                           totals[name],delta=0.001)

    def test_neutral_cycle(self):
        data = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/cycle.csv"
        rows = read(data)
        self.assertEqual(len(rows),8)
        for r in rows:
            # Separate division, exponentiation and subtraction of log K
            # introduce roundoff at the scale of the individual log constants.
            expected = (4.51383-4.478007)*1.602176634e-12/(1.380649e-16*r["T"])
            self.assertAlmostEqual(log(r["q3"]),expected,places=12)
            self.assertAlmostEqual(r["log_cycle"],log(r["qex"]/r["guard"])-expected,places=12)
            self.assertEqual(r["net_fraction"],abs(r["net"])/r["gross"])
        r = rows[-1]
        self.assertEqual((r["step"],r["k"]),(599,15))
        self.assertLess(r["q3"]*r["guard"],r["q"])
        self.assertLess(r["q"],r["qex"])
        self.assertGreater(r["nx"],0.)
        self.assertGreater(r["h2_3b"],0.)
        self.assertLess(r["hd3"],0.)

    def test_exchange_profile(self):
        frame = {"logT":[3.]}
        for name in (*CHANNELS,"net"):
            x = {"neutral":3.,"hd":-2.,"net":1.}.get(name,0.)
            frac,e = frexp(x)
            frame["frac_h2_rate_"+name]=[frac]
            frame["exp2_h2_rate_"+name]=[float(e)]
        row = dict(k=1,q=1.,q3=2.,guard=1.,qex=2.,v=1.,h2_3b=3.,fr=-1.,nx=3.)
        self.assertEqual(check([row],frame)["log_cycle"],0.)
        with self.assertRaises(ValueError):
            check([dict(row,nx=2.)],frame)

    def test_signed_channels(self):
        def shell(net,loss):
            channels = {k+"_molecules_s":0. for k in CHANNELS}
            channels.update(neutral_molecules_s=net+1,lw_molecules_s=-1.)
            return dict(net_molecules_s=net,gas_loss_erg_s=loss,**channels)
        a,b = signed_regions([shell(-2,9),shell(0,99),shell(2,-1)],[0,1,2,3],2)
        self.assertEqual((a["net_s"],b["net_s"]),(2,-2))
        self.assertEqual((a["inner_fraction"],b["inner_fraction"]),(0,1))
        self.assertEqual((a["gas_loss_erg_s"],b["gas_loss_erg_s"]),(-1,9))
        self.assertEqual((b["neutral_s"],b["lw_s"]),(-1,-1))
        _,empty = signed_regions([shell(1,0)],[0,1],1)
        self.assertIsNone(empty["inner_fraction"])

    def test_integrated_profile(self):
        grid = [0,1,2,4,8]
        self.assertEqual(region([2,-3,4,-1],grid,2),
                         dict(inner_fraction=.5,half_shell=2,left_cm=1,right_cm=2,shell90=3))
        self.assertIsNone(region([0]*4,grid,2)["shell90"])
        with self.assertRaises(ValueError):
            region([1]*4,[0,1,1,4,8],2)

    def test_sign_changes(self):
        rows = [dict(shell=1,base=2,fine=1),dict(shell=2,base=-2,fine=-1),
                dict(shell=3,base=4,fine=2)]
        self.assertEqual(coverage(rows,2,3),dict(base_fraction=.5,fine_fraction=.5,
                                                 full_L1=.5,inner_L1=.5))
        rows[0]["base"]=0
        self.assertIsNone(coverage(rows,1,3)["inner_L1"])
        with self.assertRaises(ValueError):
            coverage(rows[::-1],2,3)
        rows[1]["fine"]=float("nan")
        with self.assertRaises(ValueError):
            coverage(rows,2,3)


if __name__=="__main__":
    unittest.main()
