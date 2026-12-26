"""Verify both stage budgets and their reduction to checkpoint differences."""
from math import fsum, isfinite, sqrt
from pathlib import Path
import sys
import tomllib
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_ledger import read
from graded_timestep import read as records

DATA = ROOT/"docs/verification/graded-start/quarter/sonic/dense/jump/layer"
HEAT = ("adv","pressure","viscous","kinetic","history","gravity","convection",
        "conduction","turbulent","continuum","line","nuclear","neutrino")
IMPULSE = ("gravity","pressure","radiation","viscosity","advection")


class Layer(unittest.TestCase):
    def setUp(self):
        self.shells = read(DATA/"shells.csv")
        self.faces = read(DATA/"faces.csv")
        self.changes = read(DATA/"changes.csv")

    def test_lineage(self):
        pins = tomllib.loads((DATA/"archive.toml").read_text())
        ref = ROOT/"docs/verification/graded-transfer/options/cloud209/branch/history.csv"
        hashes = {int(r["step"]):r["parent_sha"] for r in records(ref)}
        self.assertEqual((pins["initial"],pins["endpoint"]),(hashes[688],hashes[689]))
        step, = records(DATA/"substeps.csv")
        self.assertEqual(int(step["step"]),pins["step"])
        self.assertEqual([r["k"] for r in self.changes],list(range(51,65)))
        for r in self.changes:
            self.assertEqual((r["step"],r["dt"]),(689,float(step["dt_used"])))
        gamma = 2-sqrt(2)
        for rows,index,first in ((self.shells,"k",51),(self.faces,"j",52)):
            self.assertEqual([(r["theta"],r[index]) for r in rows],
                             [(t,k) for t in (.5,1) for k in range(first,65)])
            for r in rows:
                self.assertTrue(all(map(isfinite,r.values())))
                self.assertEqual(r["factor"],1/gamma/(2-gamma) if r["theta"]==.5 else 1)
                self.assertEqual(r["h"],float(step["dt_used"])*(
                    gamma if r["theta"]==.5 else (1-gamma)/(2-gamma)))

    def test_equations(self):
        def check(change,terms):
            # Storage, flux divergences and EOS energies are differenced before
            # output. Check the archived maximum discrepancy per gross sum.
            scale = fsum(map(abs,terms))
            self.assertLessEqual(abs(change-fsum(terms)),1e-14*scale)
        for r in self.shells:
            check(r["mass"],[r["mass_in"],-r["mass_out"],r["mass_row"]])
            check(r["energy"],[r[k] for k in (*HEAT,"gas_row")])
        for r in self.faces:
            check(r["change"],[r[k] for k in (*IMPULSE,"momentum_row")])
        for a,b in zip(self.shells,self.shells[1:]):
            if a["theta"]==b["theta"]:
                self.assertEqual(a["mass_out"],b["mass_in"])

    def test_endpoints(self):
        for rows,index,start,key,stored in (
            (self.shells,"k",0,"mass","mass"),(self.shells,"k",0,"energy","energy"),
            (self.faces,"j",1,"change","momentum")):
            for change in self.changes[start:]:
                pair = [r for r in rows if r[index]==change["k"]]
                total = fsum(r["factor"]*r[key] for r in pair)
                # Reconstructing the stage momentum differences loses digits
                # to cancellation at low acceleration.
                self.assertAlmostEqual(total/change[stored],1,places=12)

    def test_sonic_pair(self):
        def total(key,lo=58,hi=59):
            return fsum(r["factor"]*r[key] for r in self.shells if lo<=r["k"]<=hi)
        self.assertAlmostEqual(total("mass")/1e27,-4.98482,places=5)
        self.assertAlmostEqual(total("viscous")/(total("energy")-total("adv")),.4282,places=4)
        self.assertAlmostEqual(total("viscous",57,60)/total("viscous",51,64),.9511,places=4)
