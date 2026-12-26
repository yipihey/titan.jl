import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_ledger import read
from hd_cooling import lte

ROOT = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/exchange"


class HDChecks(unittest.TestCase):
    def test_helmholtz_derivatives(self):
        rows = read(ROOT/"spectrum.csv")
        self.assertEqual([r["t"] for r in rows],[1000,2000,4000,6000,10000])
        for r,ref in zip(rows,read(ROOT/"partition.csv"),strict=True):
            self.assertEqual(r["reference"],ref["bound"])
            # Use the published sums and relative deviations to recover
            # the independent target. The free-energy gradient cancels
            # common binding energies much larger than kT.
            expected = ref["bound"]*(1+r["delta_hd"])/(1+r["delta_h2"])
            for key in ("target","dilute","corrected"):
                self.assertAlmostEqual(r[key],expected,places=12)
            self.assertAlmostEqual(r["charge_corrected"]/r["charge_eos"],
                                   math.exp(-43/r["t"])/1.5,places=12)
            self.assertAlmostEqual(r["energy_check"],0,places=12)
            self.assertAlmostEqual(r["cv_check"],0,places=12)

    def test_cloud(self):
        rows = read(ROOT/"cloud.csv")
        self.assertEqual(len({r["step"] for r in rows if r["k"]==1}),13)
        for r in rows:
            self.assertTrue(math.isclose(r["excitation"]+r["binding"],r["change"],rel_tol=1e-10))
            self.assertLess(r["worst"],2e-19)
            if r["step"]==0:
                self.assertEqual((r["xDp"],r["xHD"]),(1e-4,1e-5))

    def test_cooling(self):
        # A two-level system with upper state weight equal to the ground
        # weight after the Boltzmann factor. Track excluded power separately.
        loss,pop,ratio = lte([(0,1,0,False,0),(math.log(2),2,4,True,1)],1)
        self.assertEqual((loss,pop,ratio),(2,0.5,0.25))
        rows = read(ROOT/"cooling.csv")
        self.assertEqual([r["step"] for r in rows],list(range(167)))
        for r in rows:
            def emission(lte):
                return r["nHD"]/(1/lte+1/r["low"])
            self.assertTrue(math.isclose(r["emit"],emission(r["lte"]),rel_tol=1e-14))
            trial = emission(r["reference"])*r["loss"]/r["emit"]
            pair = r["h2"]+r["loss"]
            self.assertAlmostEqual((trial+r["h2"])/pair,r["pair_factor"],places=13)
            self.assertAlmostEqual(r["loss"]/pair,r["hd_fraction"],places=13)
            self.assertLess(r["excluded_ratio"],1e-104)
        self.assertEqual(max(rows,key=lambda r:r["pair_factor"])["step"],128)
        self.assertEqual(max(rows,key=lambda r:r["hd_fraction"])["step"],161)


if __name__=="__main__":
    unittest.main()
