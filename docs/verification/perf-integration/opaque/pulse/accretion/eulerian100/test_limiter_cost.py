import csv
from pathlib import Path
import unittest

from limiter_cost import attribution


class LimiterCostTests(unittest.TestCase):
    def test_crossings(self):
        row = ("H2",1,43200,1800,.7,0,1,["T"])
        series = [(m,row) for m in (0,.01,.02,.1,.15,.4)]
        a,b,c,d = attribution(series,[.01,.1,.4])
        self.assertEqual(a,[.01,.1,"all",2,1,1,1,43200,.7,0,2,"","","","T=2"])
        self.assertEqual(b[-4:-1],[1,1,1])
        self.assertEqual(c[3],2)
        with self.assertRaises(ValueError):
            list(attribution(series,[.01,.5]))

    def test_against_mass_intervals(self):
        def read(name):
            with Path(__file__).with_name(name).open() as f:
                return list(csv.DictReader(f))
        costs = read("limiter_cost.csv")
        for ref in read("comparison.csv"):
            if ref["run"]=="screened" or (ref["low"],ref["high"]) not in (("0.01","0.1"),("0.1","0.4")):
                continue
            nz = "100" if ref["run"]=="nz100" else "209"
            matched = [r for r in costs if r["nz"]==nz and r["low_Msun"]==ref["low"]
                       and r["high_Msun"]==ref["high"]]
            total,*groups = matched
            self.assertEqual(total["count"],ref["count"])
            self.assertAlmostEqual(float(total["wall_h"])*3600/float(ref["total_wall_s"]),1,6)
            self.assertEqual(int(total["rejected_E"])+int(total["rejected_N"]),int(ref["rejects"]))
            if nz=="209":
                self.assertEqual(sum(int(r["count"]) for r in groups),int(total["count"]))
                self.assertAlmostEqual(sum(float(r["wall_fraction"]) for r in groups),1)
            else:
                self.assertFalse(groups)
