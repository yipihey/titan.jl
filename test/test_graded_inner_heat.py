"""Independent checks against archived common-density and force samples."""
import csv
import math
from pathlib import Path
import sys
import unittest

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/quarter/collapse"
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_inner_heat import TERMS, integrate


def read(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


class InnerHeat(unittest.TestCase):
    def test_common_bands(self):
        rows = read("inner_heat.csv")
        self.assertEqual(len(rows),90)
        volumes = {}
        for x in rows:
            j = int(x["band"])
            v = float(x["volume"])
            self.assertAlmostEqual(v/volumes.setdefault(j,v),1)
            if j==1 or x["match"]=="local":
                self.assertAlmostEqual(float(x["nH"])/float(x["target"]),1)
            if j==1 and float(x["target"])==1e22:
                ref, = [r for r in read("dense.csv") if r["nz"]==x["nz"] and r["log_nH"]=="22"]
                self.assertAlmostEqual(float(x["T"]),float(ref["T_mass_K"]),places=8)
        for x in rows+read("inner_integrals.csv"):
            terms = [float(x[k]) for k in (*TERMS,"remainder")]
            self.assertAlmostEqual(math.fsum(terms)/float(x["total"]),1,places=13)

    def test_integral(self):
        # Nonuniform samples of a linear specific rate with varying mass.
        rows = []
        for step,t in enumerate((0.,2.,3.,5.,7.)):
            for j in range(1,10):
                m = 1+t
                rows.append(dict(step=step,band=j,seconds=t,mass=m,nH=(t+3)*2.5e21,
                                 volume=1.,mT=m,**{k:m*(j+t) for k in (*TERMS,"remainder","total")}))
        for row in integrate(rows,137):
            self.assertEqual(row["elapsed"],4.)
            self.assertEqual(row["total"],4*(row["band"]+3))

    def test_actual_duration(self):
        for x in read("inner_integrals.csv"):
            r = [a for a in read("inner_heat.csv") if a["nz"]==x["nz"] and a["match"]=="central"
                 and a["band"]==x["band"]]
            self.assertEqual(float(x["elapsed"]),float(r[-1]["seconds"])-float(r[0]["seconds"]))
