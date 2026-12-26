"""Check matched-energy profiles and the fixed-limiter transport split."""
import csv
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_energy_profile import transport
from graded_inner_advection import power


def table(name):
    with (ROOT/"docs/verification/graded-start/quarter/collapse"/name).open() as f:
        return list(csv.DictReader(f))


class EnergyProfile(unittest.TestCase):
    def test_common_sphere(self):
        core = {(r["nz"],r["log_nH"]):r for r in table("core.csv")+table("dense.csv")}
        rows = table("energy_profile.csv")
        self.assertEqual(len(rows),32)
        for x in rows:
            if x["band"]=="1":
                ref = core[x["nz"],x["log_nH"]]
                self.assertEqual(float(x["radius"]),float(ref["r_cm"]))
                self.assertAlmostEqual(float(x["T"]),float(ref["T_mass_K"]),places=9)
                self.assertAlmostEqual(float(x["xH2"]),float(ref["xH2"]),places=12)

    def test_constant_and_opposing_components(self):
        cells = [dict(r=k,u=-k,rho=1.,mass=k**3-(k-1)**3,e=k*k+10,
                      binding=-k,ion=k*k+k,inventory=10.) for k in range(1,21)]
        z = dict(r=list(range(21)),u=[-i for i in range(21)],rho=[1.]*20)
        e = [x["e"] for x in cells]
        for i,s in enumerate(transport(cells,2)):
            self.assertEqual(s["inventory"],0.)
            self.assertAlmostEqual(s["e"],s["binding"]+s["ion"])
            pair = (2*i,2*i+1)
            self.assertAlmostEqual(s["e"],sum(power(z,e,j) for j in pair)/sum(cells[j]["mass"] for j in pair))

    def test_native_integrals(self):
        for x,y in zip(table("advected_energy.csv"),table("advection.csv"),strict=True):
            for key in ("nz","band","elapsed"):
                self.assertEqual(x[key],y[key])
            self.assertAlmostEqual(float(x["e"])/float(y["native"]),1.,places=13)
