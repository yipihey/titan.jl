from pathlib import Path
import unittest

from compare_opaque import report, table

HERE = Path(__file__).parent


class Opaque(unittest.TestCase):
    def test_quadrature(self):
        for r,saved in zip(report(HERE),table(HERE/"summary.csv"),strict=True):
            self.assertEqual({k:str(v) for k,v in r.items()},saved)
            if r["method"]=="preserved":
                self.assertEqual(r["max_abs_pop_change"],0)
                self.assertEqual(r["escape_fraction"],0)

    def test_coupled(self):
        cases = {r["step"]:r["sha"] for r in table(HERE/"preserved/timings.csv")}
        self.assertEqual(set(cases),{"700","1373","4916","5068"})
        for step,sha in cases.items():
            p = HERE/"coupled"/step
            work,states,calls,stages = [table(p/(k+".csv")) for k in ("work","states","calls","stages")]
            for tag,r,s,c in zip(("control","full","opaque","repeat"),work,states,calls,strict=True):
                self.assertEqual((r["label"],s["label"],c["tag"]),(tag,)*3)
                self.assertEqual((r["matched"],r["dt_used"],c["stop"]),("true",work[0]["dt_used"],sha))
                for key in ("niters","gmres","transfers"):
                    self.assertEqual(r[key],work[0][key])
                self.assertEqual(r["transfers"],c["count"])
                pair = [a for a in stages if a["label"]==tag]
                self.assertEqual([a["point"] for a in pair],["midpoint","endpoint"])
                for a in pair:
                    for key in ("thermal","relative"):
                        self.assertLessEqual(float(a[key]),1e-6)
            self.assertEqual(states[-1],dict(states[-2],label="repeat"))


if __name__=="__main__":
    unittest.main()
