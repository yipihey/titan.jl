import csv
from math import exp,sqrt
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_cycle_replay import attempts,compare,records

ROOT = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/exchange"


class CycleTest(unittest.TestCase):
    def test_archived_attempts(self):
        rows = records(ROOT/"attempts.csv")
        self.assertEqual(len(rows),6)
        self.assertEqual({r["step"] for r in rows},{"438","530","599"})
        for control,trial in zip(rows[::2],rows[1::2],strict=True):
            for key in ("start_sha","end_sha","step","dt"):
                self.assertEqual(control[key],trial[key])
            self.assertEqual((control["label"],control["matched"]),("control","true"))
            self.assertEqual(control["advanced_s"],control["dt"])
            self.assertEqual((trial["label"],trial["ok"],trial["matched"]),("reverse","false","false"))
            self.assertEqual(float(trial["advanced_s"]),0.)
            self.assertEqual(float(trial["dt_used"]),1e-4)
            self.assertGreater(int(trial["rejected_error"]),int(trial["rejected_newton"]))

    def test_partition(self):
        rows = records(ROOT/"partition.csv")
        self.assertEqual(len(rows),5)
        for row in rows:
            r = {k:float(v) for k,v in row.items()}
            h,d = 1.6735575,3.3444944
            ratio = ((h+d)/(2*d))**1.5*(r["HD"]/3)/(r["H2"]/2)
            self.assertAlmostEqual(r["bound"]/r["three_body"],ratio,places=13)

    def test_bath(self):
        rows = records(ROOT/"clock.csv")
        self.assertEqual({r["step"] for r in rows if r["k"]=="1"},{"438","530","599"})
        for row in rows:
            r = {k:float(v) for k,v in row.items()}
            q = exp((4.51383-4.478007)*1.602176634e-12/(r["T"]*1.380649e-16))
            f = q*r["H2"]/(q*r["H2"]+r["H"])
            self.assertAlmostEqual(r["trial_target"],f,places=13)
            self.assertAlmostEqual(r["trial_s"]/r["original_s"],f/r["original_target"],places=13)
            self.assertAlmostEqual(r["trial_s"]*r["ratio"]/r["dt"],1.,places=13)
            # Independent stability function of TR-BDF2 at lambda*dt=-z.
            for name,key in (("","dt"),("min_","dt_min")):
                z = r[key]/r["trial_s"]
                delta = r["fraction"]-f
                stability = (1-(sqrt(2)-1)*z)/(1+(1-1/sqrt(2))*z)**2
                self.assertAlmostEqual(r[name+"final"],f+delta*stability,places=13)
                self.assertAlmostEqual(r[name+"exact"],f+delta*exp(-z),places=13)
        shell = next(r for r in rows if r["step"]=="599" and r["k"]=="19")
        self.assertLess(float(shell["min_mid"]),0)
        self.assertGreater(float(shell["min_exact"]),0)

    def test_endpoint_matching(self):
        def write(path,rows):
            with path.open("w",newline="") as f:
                w = csv.DictWriter(f,fieldnames=rows[0])
                w.writeheader()
                w.writerows(rows)
        with TemporaryDirectory() as tmp:
            a,b = [Path(tmp)/s for s in ("control","reverse")]
            for path in (a,b):
                path.mkdir()
                key = dict(label=path.name,step=2)
                work = dict(**key,start_sha="abc",end_sha="def",matched="true",ok="true",dt=1,dt_used=1)
                write(path/"work.csv",[work])
                write(path/"ledger.csv",[dict(**key,escaped_erg=1,held_erg=1,imbalance=0)])
                write(path/"zones.csv",[dict(**key,k=i,T=3 if i==8 and path==b else 2,
                    rho=1,u=0,H2=1,HD=0,Dp=0,Hp=0) for i in range(1,102)])
            row = next(compare(a,b))
            self.assertEqual((row["field"],row["k"],row["change"]),("T",8,0.5))
            write(b/"work.csv",[dict(work,matched="false",dt_used=0.5)])
            self.assertEqual(list(compare(a,b)),[])
            self.assertEqual(list(attempts(a,b))[-1]["advanced_s"],"0.5")
            write(b/"work.csv",[dict(work,matched="false",ok="false",dt_used=0.5)])
            self.assertEqual(list(attempts(a,b))[-1]["advanced_s"],"0")
            for change in [dict(start_sha="xyz"),dict(dt_used=0.5)]:
                write(b/"work.csv",[dict(work,**change)])
                with self.assertRaises(ValueError):
                    list(compare(a,b))


if __name__=="__main__":
    unittest.main()
