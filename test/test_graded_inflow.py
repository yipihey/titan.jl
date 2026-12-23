from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_inflow import FACES, M_SUN, YEAR, crossing, measure, split, table

DATA = ROOT/"docs/verification/graded-start/quarter/sonic/inflow"


class Inflow(unittest.TestCase):
    def test_moving_face(self):
        a,b = [0.,2.,4.],[0.,3.,6.]
        for i,j,flow,shift in [(1,2,2.,2.),(2,1,2.,-3.),(1,1,1.,0.)]:
            x,y = split(a,b,i,j)
            self.assertAlmostEqual(x*M_SUN,flow)
            self.assertAlmostEqual(y*M_SUN,shift)
            self.assertAlmostEqual((x+y)*M_SUN,b[j]-a[i])

    def test_constant_inflow(self):
        rows = [dict(run=0,face=1,radius=1.,rho=2.**i,elapsed=i*YEAR,
                     mass=1.+i,inward=1.) for i in range(4)]
        result = measure(rows,1.5,8.)
        for k in ("mean","linear_mean","trapezoid"):
            self.assertAlmostEqual(result[k],1.)
        for bad in (rows[::-1],rows[:2],[rows[0],dict(rows[1],radius=2.)]):
            with self.assertRaises(ValueError):
                crossing(bad,4.,True)

    def test_reconstruct(self):
        states = {(r["run"],r["step"]):r for r in table(DATA/"states.csv")}
        self.assertEqual(len(states),45)
        blocks = {}
        for p in table(DATA/"samples.csv"):
            state = states[p["run"],p["step"]]
            row = {k:float(v) for k,v in (p|state).items() if k!="sha" and v}
            blocks.setdefault((p["run"],p["face"]),[]).append(row)
        self.assertEqual(len(blocks),3*len(FACES))
        results = table(DATA/"rates.csv")
        self.assertEqual(len(results),len(blocks))
        for ref in results:
            rows = blocks.pop((ref["run"],ref["face"]))
            self.assertEqual([r["step"] for r in rows],list(range(620,635)))
            for k,v in measure(rows).items():
                self.assertEqual(v,float(ref[k]))
            for a,b in zip(rows,rows[1:]):
                if "flow" in b:
                    self.assertAlmostEqual(b["flow"]+b["shift"],b["surface_mass"]-a["surface_mass"],places=17)


if __name__=="__main__":
    unittest.main()
