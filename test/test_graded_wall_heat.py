"""Check the signed gas power audit independently of Julia."""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_force_rate import flux
from graded_wall_heat import integral, TERMS, FIELDS

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/quarter/collapse/heating"


def records(name):
    with (DATA/name).open() as stream:
        return [{k:float(v) for k,v in r.items() if k!="sha"} for r in csv.DictReader(stream)]


class WallHeat(unittest.TestCase):
    def test_inner_flux(self):
        rows = records("samples.csv")
        self.assertEqual(len(rows),42)
        for i in range(0,len(rows),6):
            group = rows[i:i+6]
            a = group[0]
            self.assertEqual([r["k"] for r in group],list(range(1,7)))
            # Rebuild geometry from shell mass and density. Negative mass
            # flux at the first face uses the velocity jump in shell two.
            r = [0.]
            u = [0.]+[z["v"] for z in group]
            rho = [z["rho"] for z in group]
            for z in group:
                r.append(math.cbrt(r[-1]**3+3*z["mass"]/(4*math.pi*z["rho"])))
            self.assertLess(u[1],0)
            expected = -flux(r,u,rho,1)*(u[2]-u[1])**2/8
            self.assertTrue(math.isclose(expected,a["flux"],rel_tol=32*sys.float_info.epsilon))
            self.assertEqual(a["kinetic"],a["flux"]+a["recon"])
            self.assertEqual(a["viscous"],0.)

    def test_integration(self):
        # Sub-ulp timestep at late absolute time, including a short last panel.
        t = Fraction(2**47)
        rows = records("samples.csv")
        constant = {key:rows[0].get(key,0.) for key in FIELDS}
        sample = [(t+Fraction(i,256),[constant]) for i in range(4)]
        for stride in (1,2):
            self.assertEqual(integral(sample,1,stride)["kinetic"],rows[0]["kinetic"]*3/256)
        for row in records("integrals.csv"):
            error = abs(math.fsum(row[k] for k in TERMS)+row["remainder"]-row["total"])
            self.assertLess(error,4*math.ulp(row["gross_power"]))
            self.assertLess(abs(row["kinetic"]-row["positive_kinetic"]-row["negative_kinetic"]),
                            4*math.ulp(row["positive_kinetic"]))
            self.assertLess(row["absolute_remainder"]/row["gross_power"],1e-14)
