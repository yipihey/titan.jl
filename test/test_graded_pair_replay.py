"""Check conservation, neighbouring Float64 inputs and replay identity."""
from itertools import product
from math import fsum, inf, nextafter, ulp
from pathlib import Path
import sys
import tomllib
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_timestep import read as table

BASE = ROOT/"docs/verification/graded-start/dissociation/core/retreat"
DATA = BASE/"pair"


class PairReplay(unittest.TestCase):
    def test_archive(self):
        meta = tomllib.loads((DATA/"archive.toml").read_text())
        self.assertEqual(meta["step"],640)
        pins = {int(r["step"]):r["sha"] for r in table(BASE/"endpoint.csv")}
        self.assertEqual((meta["initial"],meta["endpoint"]),(pins[639],pins[640]))
        ref, = table(BASE/"energy/substeps.csv")
        actual, = table(DATA/"substeps.csv")
        for name in ref.keys()-{"wall_s","allocated_bytes"}:
            self.assertEqual(ref[name],actual[name],name)

    def test_molecules(self):
        original = {(int(r["step"]),int(r["k"])):r for r in table(BASE/"endpoint.csv")}
        pairs = table(DATA/"pair.csv")
        expected = set(product(range(60,64),(53,256),("H2","HD")))
        for r in pairs:
            k = int(r["k"])
            expected.remove((k,int(r["bits"]),r["species"]))
            m0,m1,x0,x1,flux,chem = (float(r[s]) for s in ("m0","m1","x0","x1","flux","chem"))
            self.assertEqual(m0,float(original[639,k]["mass"]))
            self.assertEqual(m1,float(original[640,k]["mass"]))
            if r["species"]=="H2":
                self.assertEqual(x0,float(original[639,k]["x"]))
            terms = [x1,-m0*x0/m1,-flux,-chem]
            self.assertLessEqual(abs(fsum(terms)),16*max(ulp(t) for t in terms))
        self.assertFalse(expected)

    def test_neighbourhoods(self):
        pairs = {(r["k"],r["bits"],r["species"]):r for r in table(DATA/"pair.csv")}
        cases = set()
        for r in table(DATA/"neighbours.csv"):
            k,bits = r["k"],r["bits"]
            i,j = int(r["i"]),int(r["j"])
            time = float(r["theta"])
            key = (int(k),int(bits),time,i,j)
            self.assertNotIn(key,cases)
            cases.add(key)
            for species,offset in (("H2",i),("HD",j)):
                x = float(pairs[k,bits,species]["xg" if time==0.5 else "x1"])
                y = nextafter(x,inf if offset>0 else -inf) if offset else x
                self.assertEqual(y,float(r["x"+species]))
                # The frozen workspace should reproduce the full chemistry
                # residual to a few roundings on the unit fraction scale.
                self.assertLess(abs(float(r[species])-float(r["binary_"+species])),8*ulp(1.))
                if time==1.:
                    self.assertEqual(r["rounded_"+species],r["point_"+species])
            self.assertEqual(r["closed"]=="true",float(r["peak"])<=float(r["tol"]))
            self.assertLessEqual(abs(float(r["gas_erg"]))/float(r["scale"]),float(r["peak"]))
        self.assertEqual(cases,{(k,b,t,i,j) for k in range(60,64) for t in (0.5,1.)
                               for b in (53,256) for i,j in product(range(-1,2) if b==256 else (0,),repeat=2)})

    def test_matched_rate_arithmetic(self):
        rows = [r for r in table(DATA/"neighbours.csv") if
                r["bits"]=="256" and r["i"]==r["j"]=="0" and float(r["theta"])==1.]
        self.assertEqual(len(rows),4)
        for r in rows:
            for s in ("H2","HD"):
                self.assertLess(abs(float(r["point_"+s])),abs(float(r["binary_"+s])))
        shell, = [r for r in rows if r["k"]=="62"]
        original,scalar = [r for r in table(BASE/"energy/energy.csv") if float(r["theta"])==1.]
        self.assertLess(abs(float(shell["HD"])),abs(float(original["HD"])))
        self.assertGreater(abs(float(scalar["HD"])),abs(float(original["HD"])))


if __name__=="__main__":
    unittest.main()
