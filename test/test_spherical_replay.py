from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from spherical_replay import average, table

DATA = ROOT/"docs/verification/graded-start/quarter/sonic/inflow"


class SphericalReplay(unittest.TestCase):
    def test_different_clocks(self):
        rows = [dict(radius=1.,rho=r,elapsed=i*2.,native=i,trial=4.-i)
                for i,r in enumerate((.005,.010,.011,.013))]
        self.assertEqual(average(rows,None),dict(dt=4.,native=2.,trial=2.))
        self.assertEqual(average(rows,1.),dict(dt=1.,native=1.25,trial=2.75))
        with self.assertRaises(ValueError):
            average(rows,5.)

    def test_archive(self):
        ref = {(r["run"],r["face"],r["step"]):r for r in table(DATA/"samples.csv")}
        blocks = {}
        for row in table(DATA/"steady/flux.csv"):
            k = row["run"],row["face"]
            original = ref.pop((*k,row["step"]))
            self.assertEqual(row["radius"],original["radius"])
            self.assertAlmostEqual(float(row["native"])/float(original["inward"]),1.,places=13)
            blocks.setdefault(k,[]).append({key:float(v) for key,v in row.items()})
        self.assertEqual(len(blocks),12)
        checks = {(run,face,clock) for run,face in blocks for clock in ("elapsed","density")}
        for row in table(DATA/"steady/means.csv"):
            key = row["run"],row["face"]
            checks.remove((*key,row["clock"]))
            self.assertEqual([r["step"] for r in blocks[key]],list(range(620,635)))
            result = average(blocks[key],7000 if row["clock"]=="elapsed" else None)
            for field,value in result.items():
                self.assertAlmostEqual(value/float(row[field]),1.,places=13)
        self.assertFalse(checks)


if __name__=="__main__":
    unittest.main()
