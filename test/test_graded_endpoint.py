from math import isclose, ulp
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_endpoint import B, C2, balance, curvature, table

DATA = ROOT/"docs/verification/graded-start/dissociation/core/retreat"


def numeric(name):
    return {(int(r["step"]),int(r["k"])):{k:float(v) for k,v in r.items() if k!="sha"}
            for r in table(DATA/name)}


class Endpoint(unittest.TestCase):
    def test_dilution(self):
        # Changing shell mass carrying a uniform fraction has no chemical term.
        old = dict(mass=4.)
        r = dict(mass=2.,x=.25,mass_rate=-1.,adv=-.25,mix=0.)
        c = dict(x0=.25,xg=.25,h=.1,q=0.,linear=0.,raw=0.)
        self.assertEqual(balance(old,r,c)["required"],0.)
        self.assertIsNone(balance(old,r,c)["raw_ratio"])

    def test_combined_row(self):
        # Generate the tracer flux from the unsimplified conservative row.
        m0,mg,m = 4.,3.,2.
        x0,xg,x = .25,.30,.39
        h,chem,mix = .2,-.12,.01
        dm = (m-(1+B)*mg+B*m0)/h
        adv = (m*x-(1+B)*mg*xg+B*m0*x0)/h-chem-mix
        q = h*chem/m
        out = balance(dict(mass=m0),dict(mass=m,x=x,mass_rate=dm,adv=adv,mix=mix),
                      dict(x0=x0,xg=xg,h=h,q=q,linear=q,raw=q))
        self.assertAlmostEqual(out["required"],q)

    def test_measured(self):
        rows = numeric("endpoint.csv")
        inc = numeric("increments.csv")
        result = numeric("balance.csv")
        peaks = {int(r["step"]):r for r in table(DATA/"peaks.csv")}
        self.assertEqual(len(rows),128)
        self.assertEqual(set(inc),{(i,62) for i in range(636,641)})
        self.assertEqual(set(result),set(inc))
        for key,c in inc.items():
            i,k = key
            a,r = rows[i-1,k],rows[key]
            e = peaks[i]
            self.assertEqual((e["family"],int(e["component"]),int(e["k"])),("x",2,k))
            self.assertTrue(isclose(curvature(e),float(e["value"]),rel_tol=1e-10))
            self.assertEqual([float(e[x]) for x in ("before","mid","after")],[a["x"],c["xg"],r["x"]])
            self.assertEqual(c["h"],C2*r["dt"])
            terms = balance(a,r,c)
            for name,value in terms.items():
                self.assertEqual(value,result[key][name])
            self.assertLess(abs(terms["conditional_gap"]+c["shift_ulp"]*ulp(r["x"])),8*ulp(r["x"]))
            for field in ("linear","half"):
                self.assertLess(abs(c[field]-c["q"]),1e-15)
            self.assertLess(terms["conditional_rate"],0.)
            self.assertGreater(terms["endpoint_adv"]+terms["endpoint_mix"]+terms["conditional_rate"],0.)


if __name__=="__main__":
    unittest.main()
