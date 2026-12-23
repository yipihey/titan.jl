"""Independent consistency checks for the three-grid collapse comparison."""
import csv
import math
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1]/"docs/verification"


class Core(unittest.TestCase):
    def test_matching(self):
        pins = (DATA/"graded-transfer/options/cloud209/branch/parent/through717.sha256").read_text().splitlines()
        early = (DATA/"graded-transfer/cloud209/through528.sha256").read_text().splitlines()
        early += (DATA/"graded-transfer/cloud209/steps529-549.sha256").read_text().splitlines()
        rows = []
        for name in ("core.csv", "dense.csv"):
            with (DATA/"graded-start/quarter/collapse"/name).open() as stream:
                rows.extend(csv.DictReader(stream))
        self.assertEqual([(int(r["log_nH"]),int(r["nz"])) for r in rows],
                         [(n,z) for n in (12,15,17,18,19,20,21,22) for z in (101,137,209)])
        self.assertEqual(len({r["r_cm"] for r in rows}),1)
        for r in rows:
            get = lambda key: float(r[key])
            self.assertEqual(get("right"),get("left")+1)
            self.assertTrue(0 < get("weight") <= 1)
            if r["nz"] == "209":
                for side in ("left","right"):
                    entry = f'{r[side+"_sha"]}  ck/ck_{int(r[side]):09d}.h5'
                    self.assertIn(entry,pins)
                    if int(r["log_nH"]) <= 19:
                        self.assertIn(entry,early)
            volume = 4*math.pi*get("r_cm")**3/3
            n = 10**get("log_nH")
            self.assertAlmostEqual(get("mass_g")*.75/(1.6735575e-24*volume*n),1)
            self.assertAlmostEqual(get("hydrogen")/(volume*n),1)
            self.assertAlmostEqual(2*get("molecules")/get("hydrogen"),get("xH2"))
            if r["nz"] == "101":
                self.assertAlmostEqual(get("T_cell1"),get("T_mass_K"))
                self.assertAlmostEqual(get("T_cell2"),get("adjacent_T"))
                self.assertAlmostEqual(get("x_chem_2_cell1"),get("xH2"))
            forces = list(map(get,("pressure","gravity","radiation","viscosity","advection")))
            # Stored net and components are independently rounded to Float32.
            self.assertLessEqual(abs(sum(forces)-get("net")),2**-23*sum(map(abs,forces)))
