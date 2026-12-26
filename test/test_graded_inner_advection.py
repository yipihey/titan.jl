"""Check the common-grid advection replay against native gas budgets."""
import csv
import math
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"docs/verification/graded-start/quarter/collapse"
sys.path.insert(0,str(ROOT/"scripts"))
from graded_inner_advection import paired, power, shell_volume


class InnerAdvection(unittest.TestCase):
    def test_reference_and_pairing(self):
        r = [float(j) for j in range(41)]
        rho = [1+i/16 for i in range(40)]
        m = [q*shell_volume(a,b) for q,a,b in zip(rho,r,r[1:])]
        z = dict(r=r,rho=rho,u=[-x for x in r],mass=m,e=[i*i for i in range(40)])
        p = paired(z)
        for i in range(20):
            self.assertEqual(p["u"][i],z["u"][2*i])
            expected = math.fsum(m[j]*z["e"][j] for j in (2*i,2*i+1))
            self.assertAlmostEqual(p["mass"][i]*p["e"][i]/expected,1.)
            self.assertAlmostEqual(p["rho"][i]*shell_volume(2*i,2*i+2)/p["mass"][i],1.)
        for k in range(18):
            self.assertEqual(power(p,[42.]*20,k),0)
            shifted = power(p,[v+32 for v in p["e"]],k)
            self.assertAlmostEqual(shifted/power(p,p["e"],k),1.,places=12)

    def test_replay(self):
        with (DATA/"inner_integrals.csv").open() as f:
            native = [x for x in csv.DictReader(f) if x["stride"]=="1"]
        with (DATA/"advection.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(sum(int(x["checks"]) for x in rows),1404)
        for x,y in zip(rows,native,strict=True):
            for key in ("nz","band","elapsed"):
                self.assertEqual(x[key],y[key])
            # Measured rounding when converting solar radii back to cm
            # and reconstructing the limiter in Python on these profiles.
            self.assertLessEqual(float(x["max_error"]),1e-14)
            self.assertAlmostEqual(float(x["native"])/float(y["advection"]),1.,places=13)
            if x["nz"]=="137":
                self.assertEqual(x["native"],x["common"])
