from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_drain import CASES, align, budget, interpolate, restrict, table

DATA = ROOT/"docs/verification/collapse-clock/front/paired/retreat/aligned"


class Drain(unittest.TestCase):
    def test_nested_contraction(self):
        r = [float(i*i) for i in range(77)]
        z = dict(r=r,u=[-2*x for x in r],rho=[3.]*76)
        original = budget(z,60,64)
        for m in (1,2,4):
            coarse = restrict(z,4,m)
            self.assertEqual(coarse["r"],r[::4//m])
            self.assertEqual(coarse["u"],z["u"][::4//m])
            b = budget(coarse,15*m,16*m)
            self.assertAlmostEqual(b["mass"]/original["mass"],1.)
            self.assertAlmostEqual(b["rate"],6.,places=12)
        with self.assertRaises(ValueError):
            restrict(z,4,3)

    def test_windows(self):
        raw = table(DATA/"snapshots.csv")
        saved = table(DATA/"aligned.csv")
        for run,n,start,end in CASES:
            rows = [{k:float(v) if v else None for k,v in row.items() if k!="sha"}
                    for row in raw if int(row["run"])==run]
            self.assertEqual([r["step"] for r in rows],list(range(start,end+1)))
            result = list(align(rows))
            self.assertAlmostEqual(result[0]["rate"],0.,places=18)
            self.assertEqual(result[0]["drained"],0.)
            self.assertEqual([r["seconds"] for r in result],[0,5000,10000,14000])
            for a,b in zip(result,[r for r in saved if int(r["run"])==run],strict=True):
                for k,v in a.items():
                    self.assertEqual(v,float(b[k]) if b[k] else None)
                if n<=2:
                    self.assertAlmostEqual(a["rate"],a[f"rate{n}"],places=18)
            with self.assertRaises(ValueError):
                list(align(rows[:2]))
        with self.assertRaises(ValueError):
            interpolate({}, {}, 1.1, "rate")


if __name__=="__main__":
    unittest.main()
