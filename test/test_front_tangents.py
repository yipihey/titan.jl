"""Checks for the D1 thermal finite difference reduction."""
import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import front_tangents as probe


class Front(unittest.TestCase):
    def test_piecewise_weight(self):
        # The third-degree term drops out of a centered five-point
        # estimate. The signed fourth-degree term still contributes.
        def f(x):
            return x-7*x**3/6+21*x**3*abs(x)/8
        def difference(h,method):
            weights,denom=probe.WEIGHTS[method]
            return sum(w*(f(i*h)-f(-i*h)) for i,w in enumerate(weights,1))/(denom*h)
        h=1/8
        for m in probe.WEIGHTS:
            fine=difference(h,m)
            self.assertAlmostEqual((fine-1)/h**3,probe.prediction(m),places=11)
            self.assertAlmostEqual(probe.extrapolate(fine,difference(2*h,m)),1.)

    def test_missing_or_changed_stencil(self):
        def row(h,node):
            return dict(curve="native",h=h,node=node,tdc=0,phase=0,scale=1,base=1,ad=1,
                        quartic=1,fd5=1,fd7=1,fd9=1)
        for bad,reason in (({"node":2},"Mismatched stencil"),({"ad":float("nan")},"Invalid derivative"),
                           ({"scale":0},"Invalid derivative")):
            with self.assertRaisesRegex(ValueError,reason):
                probe.summarize(iter([row(probe.STEPS[0],1)|bad]))
        data=[row(probe.STEPS[0],j) for j in probe.NODES]
        data.append(row(probe.STEPS[1],1)|{"ad":2})
        with self.assertRaisesRegex(ValueError,"Changed base state"):
            probe.summarize(iter(data))
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            probe.summarize(iter([]))

    def test_recorded_results(self):
        path=ROOT/"docs/verification/production-slopes/tangents/summary.csv"
        with path.open() as f:
            table=list(csv.DictReader(f))
        extrapolated=[r for r in table if r["metric"]=="extrapolated"]
        self.assertEqual(len(extrapolated),8)
        for r in extrapolated:
            self.assertLess(float(r["best"]),2e-9)
            self.assertLess(float(r["pair"]),1e-8)
        for curve in ("exponential","rational"):
            check=[r for r in table if r["curve"]==curve and r["metric"]=="fd5" and float(r["max_h"])==0.16]
            self.assertEqual(len(check),8)
            for r in check:
                self.assertLess(float(r["best"]),2e-9)
                self.assertLess(float(r["pair"]),1e-8)


if __name__=="__main__":
    unittest.main()
