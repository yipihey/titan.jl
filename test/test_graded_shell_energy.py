"""Cross-check the step replay against the live ledger and the endpoint-only audit."""
from math import fsum, ulp
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from central_h2_budget import C2, GAMMA
from graded_timestep import read as table

DATA = ROOT/"docs/verification/graded-start/dissociation/core/retreat/energy"


def one(name):
    row, = table(DATA/(name+".csv"))
    return row


class HeldEnergy(unittest.TestCase):
    def test_archived_step(self):
        a,b = one("solver"),one("substeps")
        for name in ("step","time_s","time_lo_s","mode","rejected_newton","rejected_error"):
            self.assertEqual(a[name],b[name])
        for live,replay in (("dt_s","dt_used"),("error_estimate","err_est")):
            self.assertEqual(float(a[live]),float(b[replay]))
        ledger = one("conservation")
        for live,replay in (("h2_escaped_erg","escaped_erg"),("imbalance","imbalance"),("dE_tot","dE_tot")):
            self.assertEqual(float(ledger[live]),float(b[replay]))
        for key in ("delta_rho_max","delta_T_max","delta_xH2_max"):
            self.assertEqual(float(one("resolution")[key]),0.)

    def test_molecular_budget(self):
        a = {k:float(v) for k,v in one("inventory").items()}
        e, = [r for r in table(DATA.parent/"peaks.csv") if int(r["step"])==a["step"]]
        self.assertEqual(a["shell"],int(e["k"]))
        for k,v in zip(("x0","xg","x1"),("before","mid","after")):
            self.assertEqual(a[k],float(e[v]))
        # Both stages carry inflowing material. Remove dilution once across
        # the full interval and compare to the high precision conditional x.
        dx = fsum((a["adv"],a["mix"],a["chem_x"]))
        self.assertLess(abs(dx-(a["x"]-a["x0"])),16*ulp(a["x"]))
        self.assertLess(abs(a["linear"]-a["chem_x"]),1e-14)
        self.assertLess(abs(a["x"]-a["x1"]),1e-14)
        self.assertGreater(a["x1"],a["x0"])
        self.assertLess(a["m1"]*a["x1"],a["m0"]*a["x0"])
        self.assertLess(a["chem_x"],a["raw"])
        self.assertLess(a["raw"],0.)
        # flux_x includes advection of the initial fraction.
        inventory = (a["m1"]*a["x1"]-a["m0"]*a["x0"])/a["m1"]
        self.assertLess(abs(inventory-a["flux_x"]-a["chem_x"]),1e-14)

    def test_stage_closure(self):
        a = one("inventory")
        rows = table(DATA/"energy.csv")
        self.assertEqual(len(rows),4)
        for theta,weight,key in ((0.5,GAMMA,"xg"),(1.,C2,"x1")):
            ref,trial = [r for r in rows if float(r["theta"])==theta]
            self.assertEqual((ref["name"],trial["name"]),("original","linear"))
            self.assertEqual(ref["closed"],"true")
            self.assertEqual(trial["closed"],"true")
            self.assertGreater(abs(float(trial["HD"])),abs(float(ref["HD"])))
            self.assertEqual(float(ref["xH2"]),float(a[key]))
            if theta==1.:
                endpoint, = [r for r in table(DATA.parent/"balance.csv") if r["step"]==a["step"]]
                self.assertAlmostEqual(float(ref["H2"]),float(endpoint["raw_gap"]),delta=ulp(float(a["x1"])))
            for row in (ref,trial):
                self.assertEqual(row["shell"],row["k"])
                self.assertEqual(float(row["h"]),weight*float(a["dt"]))
                peak,tol = float(row["peak"]),float(row["tol"])
                self.assertEqual(row["closed"]=="true",peak<=tol)
                self.assertLessEqual(abs(float(row["gas_erg"]))/float(row["scale"]),peak)


if __name__=="__main__":
    unittest.main()
