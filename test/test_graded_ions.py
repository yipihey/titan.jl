"""Cross-check ion sources and conditional increments against saved shell rows."""
import csv
from decimal import Decimal, localcontext
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from graded_ions import pairs, solve_pair, sources
from central_h2_budget import B

DATA = ROOT / "docs/verification/graded-start/dissociation/core"


class Ionization(unittest.TestCase):
    def test_ion_rows(self):
        for grid, nz, step, n in (("coarse",101,638,1), ("fine",137,636,2)):
            directory = DATA / grid
            with (directory / "block.csv").open() as stream:
                block = {(int(r["bins"]),int(r["bin"]),int(r["k"]),
                          float(r["theta"]),int(r["j"])): r
                         for r in csv.DictReader(stream) if float(r["scale"]) == 1}
            data = dict(pairs(directory / "ions.csv"))
            self.assertEqual(set(data), {(nz,step,b,i,k) for b in (1,2,4)
                                          for i in range(1,b+1) for k in range(1,n+1)})
            for key, pair in data.items():
                mid, end = pair
                for j in "HD":
                    start = float(mid["old_mass"])*float(mid["old_"+j])
                    middle = float(mid["mass"])*float(mid["end_"+j])
                    self.assertAlmostEqual(float(end["old_mass"])*float(end["old_"+j])/middle,
                                           (middle+B*(middle-start))/middle, delta=5e-16)
                for r, approx, short, ref in zip(pair, solve_pair(pair,0),
                                                  solve_pair(pair,48), solve_pair(pair,80)):
                    self.check_channels({k:float(v) for k,v in r.items()})
                    for j, num in zip("HD",(1,5)):
                        row = block[(*key[2:],float(r["theta"]),num)]
                        self.assertEqual(float(row["saved"]), float(r["end_"+j]))
                        target = ref["q_"+j]
                        self.assertGreater(target, 0)
                        self.assertLess(abs(target-short["q_"+j]), Decimal("1e-44"))
                        self.assertLess(abs(ref["error_"+j]), Decimal("1e-60"))
                        self.assertLess(abs(ref["zero_distance_"+j]), 1)
                        self.assertAlmostEqual(approx["q_"+j], float(target), delta=5e-16)
                        self.assertAlmostEqual(float(row["required"]),float(target),delta=2e-15)
                        self.assertAlmostEqual(float(ref["required_"+j]),float(target),delta=2e-15)
                        gap = r["res_"+j]*r["h"]/r["mass"]
                        self.assertAlmostEqual(float(gap+ref["raw_"+j]),float(target),delta=5e-15)

    def check_channels(self, r):
        n = r["nH_tot"]
        m = n*r["d_over_h"]
        h = n*(1-r["hp"]-r["h2"]-r["d_over_h"]*r["xHD"])
        d = m*(1-r["xDp"]-r["xHD"])
        hp, dp = n*r["hp"], m*r["xDp"]
        self.assertEqual(r["net"], r["ion"]*h-r["rec"]*hp)
        self.assertEqual(r["di"], r["ion"]*d-r["rec"]*dp)
        self.assertEqual(r["cx"], r["k50"]*d*hp-r["k51"]*dp*h)
        self.assertEqual(r["fr"], r["k52"]*dp*(0.5*n*r["h2"])-r["k53"]*(m*r["xHD"])*hp)
        self.assertEqual(r["H"], (r["net"]-r["cx"]+r["fr"])/n)
        self.assertEqual(r["D"], (r["cx"]-r["fr"]+r["di"])/m)

    def test_exchange_conserves_charge(self):
        with localcontext() as ctx:
            ctx.prec = 64
            # Unequal atomic and molecular abundances activate both reactions.
            r = {k:Decimal(v) for k,v in dict(nH_tot="2e21", d_over_h="2e-5",
                 h2=".12", xHD=".02", k50="2e-9", k51="3e-9", k52="1e-9",
                 k53="7e-10", ion="0", rec="0").items()}
            h, d = sources(r, Decimal(".15"), Decimal(".4"))
            self.assertNotEqual(h, 0)
            self.assertEqual(h+r["d_over_h"]*d, 0)


if __name__ == "__main__":
    unittest.main()
