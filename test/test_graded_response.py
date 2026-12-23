"""Verify the conditional H/D stage changes, transport and radiation ledger."""
from pathlib import Path
import csv
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_charge import DATA
from central_h2_budget import B

MODES = ("fit","table","neutral","ionic")


def records(grid, name, *keys):
    result = {}
    with (DATA/grid/(name+".csv")).open() as stream:
        for row in csv.DictReader(stream):
            r = {k:float(v) if k!="mode" else v for k,v in row.items()}
            idx = tuple(r[k] for k in ("bins","bin","k","theta",*keys))
            if idx in result:
                raise ValueError("Duplicate row")
            result[idx] = r
    return result


class MolecularResponse(unittest.TestCase):
    def test_cloud(self):
        for grid,step,change in (("early166",166,-0.00126117),("early438",438,-0.0328423)):
            ratios = list(csv.DictReader((DATA/grid/"ratios.csv").read_text().splitlines()))
            cloud = csv.DictReader((DATA/"../../exchange/cloud.csv").read_text().splitlines())
            endpoint = next(r for r in cloud if int(r["step"])==step and int(r["k"])==1)
            self.assertEqual(len(ratios),2)
            for k in ("T","bound","neutral","charged"):
                self.assertEqual(float(endpoint[k]),float(ratios[1][k]))
            ir = records(grid,"ir","mode")
            bath = records(grid,"bath","j")
            sol = records(grid,"response","mode","bits","j")
            self.assertEqual(len(ir),8)
            self.assertEqual(len(sol),64)
            for stage in (0.5,1.):
                key = (1,1,1,stage)
                for mode in ("fit","neutral","ionic","bound"):
                    r = ir[(*key,mode)]
                    self.assertLess(r["charge_error"],1e-66)
                    self.assertGreater(r["net"],0)
                    E = bath[(*key,1)]["E1"]
                    self.assertAlmostEqual((r["net"]+2.99792458e10*r["absorption"]*E)
                                           /r["emission"],1.,delta=5e-16)
                    for j in (1,2,5,6):
                        a,b = (sol[(*key,mode,bits,j)] for bits in (192,256))
                        self.assertEqual(a["x"],b["x"])
                        self.assertEqual(a["q"],b["q"])
                        self.assertLess(abs(sol[(*key,"fit",256,j)]["delta"]),1e-14)
            def loss(mode):
                return ir[1,1,1,1.,mode]["net"]
            self.assertAlmostEqual(loss("bound")/loss("fit")-1,change,delta=5e-8)

    def test_response(self):
        for grid,n in (("coarse",1),("fine",2)):
            bath = records(grid,"bath","j")
            ions = records(grid,"ions")
            sol = records(grid,"response","mode","bits","j")
            ir = records(grid,"ir","mode")
            self.assertEqual(len(bath), 14*n*4)
            self.assertEqual(len(sol), len(bath)*8)
            self.assertEqual(len(ir), 14*n*4)
            for idx, r in bath.items():
                *stage,j = idx
                b,sub,k,theta = stage
                atom = ions[tuple(stage)]
                for key in ("T","h","old_mass","eval_mass","mass","ion","rec","net"):
                    self.assertEqual(r[key],atom[key])
                self.assertEqual(r["stage_x"],atom[{1:"hp",2:"h2",5:"xDp",6:"xHD"}[j]])
                if j in (1,5):
                    self.assertEqual(r["dx"],atom["H" if j==1 else "D"])
                ref = sol[(*stage,"fit",256,j)]
                self.assertLess(abs(ref["delta"]),1e-15)
                for mode in MODES:
                    v = sol[(*stage,mode,256,j)]
                    other = sol[(*stage,mode,192,j)]
                    for key in ("x","q","delta"):
                        self.assertEqual(v[key],other[key])
                    self.assertLess(max(v["err"],other["err"]),1e-25)
                    self.assertAlmostEqual(v["delta"],theta*(v["x"]-r["x"]),delta=5e-17)
                    mid = bath[b,sub,k,0.5,j]
                    history = mid["old_mass"]*mid["old_x"]
                    if theta==1:
                        m = mid["mass"]*sol[b,sub,k,0.5,mode,256,j]["x"]
                        history = m+B*(m-history)
                    pred = (history+r["h"]*r["flux"])/r["mass"]
                    self.assertAlmostEqual(pred+v["q"], v["x"], delta=3e-16)
                    relative = (v["delta"]-ref["delta"])/r["stage_x"]
                    if j==2:
                        self.assertLess(abs(relative),6.5e-6)
                    if j==6:
                        lo,hi = {"fit":(-1e-14,1e-14),"neutral":(-.14,-.13),
                                 "ionic":(.34,.37),"table":(-.004,-.003)}[mode]
                        self.assertTrue(lo<relative<hi)
            for idx, r in ir.items():
                self.assertLess(r["charge_error"],1e-70)
                self.assertGreater(r["emission"],0)
                self.assertGreater(r["absorption"],0)
                self.assertLess(abs(r["net"]),5e-16*r["emission"])
                # Independently reconstruct the absorbed power c alpha E.
                E = bath[(*idx[:4],1)]["E1"]
                absorbed = 2.99792458e10*r["absorption"]*E
                self.assertAlmostEqual((absorbed+r["net"])/r["emission"],1.,delta=5e-16)


if __name__ == "__main__":
    unittest.main()
