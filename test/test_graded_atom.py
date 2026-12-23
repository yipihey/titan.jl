"""Compare levels, continuum currents, ion exchange and equilibrium paths."""
import csv
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1] / "docs/verification/graded-start/dissociation/core"


def records(path):
    with (DATA/path).open() as stream:
        for row in csv.DictReader(stream):
            yield {k: v if k in ("species", "refine") else float(v) for k,v in row.items()}


def imbalance(row):
    return abs(row["ion"]*row["nb"]/(row["rec"]*row["ni"]) - 1)


class AtomicBalance(unittest.TestCase):
    def test_independent_matrix(self):
        for path, count in (("lte.csv",24), ("coarse/atoms.csv",6), ("fine/atoms.csv",12)):
            rows = list(records(path))
            self.assertEqual(len(rows), 2*count)
            for a, b in zip(rows[::2],rows[1::2]):
                self.assertEqual((a["bits"], b["bits"]), (128,256))
                for k in ("T","species","N","ne","nb","ni","ion","rec"):
                    self.assertEqual(a[k], b[k])
                for r in (a,b):
                    self.assertGreaterEqual(r["minimum_fraction"], 0.)
                    self.assertLess(r["normalization"], 1e-34)
                    self.assertLess(r["l1"], 4e-16)
                    for k in ("ion","rec"):
                        self.assertGreater(r[k],0)
                        self.assertLess(abs(r["saved_"+k]/r[k]-1),5e-14)

    def test_equilibrium_reference(self):
        rows = [r for r in records("lte.csv") if r["bits"]==256]
        dense = [r for r in rows if r["refine"]=="false" and 29000 < r["T"] < 31000]
        self.assertEqual(len(dense), 6)
        self.assertGreater(min(map(imbalance,dense)), 2e-10)
        refined = [r for r in rows if r["refine"]=="true"]
        self.assertEqual(len(refined), 12)
        self.assertLess(max(map(imbalance,refined)), 2e-14)

    def test_exchange_paths(self):
        # These ranges characterize the archived fits. They expose a
        # discrepancy, not a physical requirement for future models.
        rates = {r["T"]: r for r in records("exchange.csv")}
        def ratios(r):
            return r["k50"]/r["k51"]*r["k52"]/r["k53"], r["k54"]/r["k55"]
        charged, neutral = ratios(rates[2000])
        self.assertAlmostEqual(charged/neutral, 0.495394, places=5)
        total = 0
        for grid in ("coarse","fine"):
            atoms = {(a["theta"],a["k"]): a for a in records(grid+"/atoms.csv")
                     if a["bits"]==256 and a["species"]=="H"}
            for r in records(grid+"/ions.csv"):
                total += 1
                f = rates[r["T"]]
                for k in ("k50","k51","k52","k53"):
                    self.assertEqual(f[k], r[k])
                n = r["nH_tot"]
                d = n*r["d_over_h"]
                h = n*(1-r["hp"]-r["h2"]-r["d_over_h"]*r["xHD"])
                h2 = n*r["h2"]/2
                hd = d*r["xHD"]
                neutral_d = d*(1-r["xDp"]-r["xHD"])
                if r["bins"]==1:
                    atom = atoms[r["theta"],r["k"]]
                    self.assertEqual(atom["nb"],h)
                    self.assertEqual(atom["saved_ion"], r["ion"])
                    self.assertEqual(atom["saved_rec"], r["rec"])
                self.assertTrue(3.9e-7 < r["net"]/(r["ion"]*h) < 4e-7)
                self.assertLess(abs(1-(r["cx"]-r["fr"])/r["net"]),7e-9)
                charged, neutral = ratios(f)
                self.assertTrue(1.01 < f["binding"] < 1.02)
                self.assertTrue(1.50 < charged < 1.52)
                self.assertTrue(5.87 < neutral < 5.89)
                self.assertTrue(1.46 < hd*h/(h2*neutral_d) < 1.48)
                nx = f["k54"]*neutral_d*h2-f["k55"]*hd*h
                self.assertTrue(9e27 < nx+r["fr"] < 1.1e28)
        self.assertEqual(total,42)


if __name__ == "__main__":
    unittest.main()
