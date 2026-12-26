"""Check closed neutral chemistry independently of the Julia elimination."""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path
import unittest
import sys


ROOT = Path(__file__).resolve().parents[1]/"docs/verification/graded-start"
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from collapse_clock import molecular_fraction


class Stationary(unittest.TestCase):
    def test_recovery_without_circulation(self):
        with (ROOT/"exchange/stationary.csv").open() as f:
            rows = list(csv.DictReader(f))
        for nz,k in (("101","1"),("137","1"),("137","2")):
            sample = [r for r in rows if (r["nz"],r["k"])==(nz,k)]
            hydrogen = [molecular_fraction(float(r["K2"])/float(r["Htot"])) for r in sample]
            balanced = [2*float(r["ref_H2"])/float(r["Htot"]) for r in sample]
            for x,y in zip(hydrogen,balanced,strict=True):
                self.assertLess(abs(x-y),2.28e-5)
            for curve in (hydrogen,balanced):
                self.assertLess(curve[2],curve[0])
                self.assertGreater(curve[5],curve[2])
                self.assertLess(curve[6],curve[5])

    def test_cloud(self):
        with (ROOT/"turnover/pair.csv").open() as f:
            hashes = {(r["nz"],r["step"],r["k"]):r["sha"] for r in csv.DictReader(f)}
        with (ROOT/"exchange/stationary.csv").open() as f:
            rows = list(csv.DictReader(f))
        keys = [(int(r["nz"]),int(r["step"]),int(r["k"])) for r in rows]
        self.assertEqual(keys,[(nz,step,k) for nz,steps in
            ((101,[437,447,448,456,457,466,493]),(137,[439,449,450,458,459,468,494]))
            for step in steps for k in ([1] if nz==101 else [1,2])])
        with localcontext() as ctx:
            ctx.prec = 60
            for row in rows:
                key = row["nz"],row["step"],row["k"]
                if key in hashes:
                    self.assertEqual(row["sha"],hashes[key])
                r = {k:D(v) for k,v in row.items() if k!="sha"}
                for ref in (False,True):
                    self.balance(r,ref)
                # Each concentration is rounded separately for the CSV.
                # Bound subtraction error using the gross binding density.
                ev = D("1.602176634e-12")
                delta = -ev*sum(D(e)*(r["ref_"+k]-r["old_"+k])
                                for k,e in (("H2","4.478007"),("HD","4.51383")))
                tol = D("1e-15")*ev*5*r["Htot"]
                self.assertAlmostEqual(delta,r["delta_binding"]*r["rho"],delta=tol)
                scale = (r["Htot"]+r["Dtot"])*D("1.380649e-16")*r["T"]
                self.assertAlmostEqual(delta,r["delta_over_kT"]*scale,delta=tol)

    def balance(self,r,ref):
        prefix = "ref_" if ref else "old_"
        h,y,z = (r[prefix+k] for k in ("H","H2","HD"))
        c,k2,a = r["C"],r["K2"],r["a"]
        kd = k2/r["bound"] if ref else r["KD"]
        b = a/r["bound"] if ref else r["b"]
        d = r["Dtot"]-z
        self.assertGreater(min(h,y,z,d),0)
        self.assertAlmostEqual(h+2*y+z,r["Htot"],delta=D("1e-15")*r["Htot"])
        j = D(0) if ref else r["cycle"]
        # One circulating current balances all three pairs. Allow for
        # CSV rounding of the gross forward and backward rates.
        for plus,minus in ((c*h*h,c*k2*y),(c*kd*z,c*h*d),(a*d*y,b*h*z)):
            self.assertAlmostEqual(plus-minus,j,delta=D("2e-14")*(plus+minus))

        def source(u,v):
            H = r["Htot"]-2*u-v
            atom = r["Dtot"]-v
            exchange = a*atom*u-b*H*v
            return c*(H*H-k2*u)-exchange,c*(atom*H-kd*v)+exchange

        # Central differences are exact for this quadratic source at
        # fixed coefficients. Use one molecule/cm³ in each direction.
        p,s = ((i-j)/2 for i,j in zip(source(y+1,z),source(y-1,z)))
        q,t = ((i-j)/2 for i,j in zip(source(y,z+1),source(y,z-1)))
        fast,slow = (1/r[("ref_" if ref else "")+k] for k in ("fast","slow"))
        self.assertGreater(fast,slow)
        self.assertGreater(slow,0)
        self.assertAlmostEqual(-p-t,fast+slow,delta=D("1e-13")*fast)
        self.assertAlmostEqual(p*t-s*q,fast*slow,delta=D("1e-13")*fast*slow)


if __name__=="__main__":
    unittest.main()
