import csv
from fractions import Fraction
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_interpolation import interpolate


def records(name):
    with (ROOT/"docs/verification/graded-start"/name).open() as f:
        return list(csv.DictReader(f))


class DensityFits(unittest.TestCase):
    def test_unequal_quadratic(self):
        epoch = Fraction(10**15)
        rows = [(1,epoch+Fraction(m*m,1000),m,m*m,2*m,m*m/5) for m in (1,2,4,7)]
        fits = dict(interpolate(rows,3))
        for label in ("earlier","later"):
            t,T,x = fits[label]
            self.assertAlmostEqual(float(t-epoch),0.009)
            self.assertAlmostEqual(T,3.)
            self.assertAlmostEqual(x,0.3)
        with self.assertRaises(ValueError):
            list(interpolate(rows,5))
        with self.assertRaises(ValueError):
            list(interpolate([rows[1],*rows[1:]],3))

    def test_independent_linear_check(self):
        ages = {r["logn"]:r for r in records("ages.csv") if int(r["logn"])>=11}
        central = {(r["logn"],r["field"]):r for r in records("central.csv")}
        fits = records("interpolation.csv")
        self.assertEqual([(r["logn"],r["fit"]) for r in fits],
                         [(n,name) for n in ages for name in ("linear","earlier","later")])
        for r in fits[::3]:
            n = r["logn"]
            self.assertAlmostEqual(float(r["delay_s"]),float(ages[n]["delay_s"]),delta=1e-6)
            for key,field in (("delta_T","T_mass_K"),("delta_xH2","xH2")):
                self.assertAlmostEqual(float(r[key]),float(central[n,field]["change"]),delta=1e-12)


if __name__=="__main__":
    unittest.main()
