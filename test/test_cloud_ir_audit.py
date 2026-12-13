"""Checks on archived angular sweeps. No local run directory is required."""
import csv
import hashlib
import math
from pathlib import Path
import unittest

DOC = Path(__file__).resolve().parents[1]/"docs/verification"
RAYS = DOC/"red/density/settling/rays"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class IRHistory(unittest.TestCase):
    def test_archived_sweeps(self):
        for name,prefix,count in (("red",RAYS/"fit",88),("z19",DOC/"h2/exchange/cia/z19",255)):
            digest = hashlib.sha256((prefix/"prefix.sha256").read_bytes()).hexdigest()
            audit = read(RAYS/(name+"-audit.csv"))
            self.assertEqual(len(audit),count)
            records = zip(audit,read(RAYS/(name+".csv")),read(prefix/"solver.csv"),strict=True)
            for i,(row,base,clock) in enumerate(records,1):
                self.assertEqual(row["prefix_sha256"],digest)
                self.assertEqual(int(row["step"]),i)
                self.assertEqual(row["step"],base["step"])
                for key in ("step","time_s","time_lo_s","dt_s"):
                    self.assertEqual(float(row[key]),float(clock[key]))
                x = {k:float(v) for k,v in base.items()}
                self.assertTrue(all(map(math.isfinite,x.values())))
                self.assertEqual(x["time"],float(row["time_s"]))
                self.assertEqual(x["dt"],float(row["dt_s"]))
                self.assertEqual(x["excess2"]/x["bath"],float(row["excess_over_bath"]))
                self.assertEqual(x["evolved2"]/(x["bath"]+x["excess2"]),float(row["evolved_over_replay"]))
                self.assertGreater(x["min_ratio"],0)
                self.assertLess(x["scatter_depth"],1)
                # Rounded up to the next decade above the observed maxima.
                self.assertLess(x["gap"]/x["scale"],1e-13)
                self.assertLess(abs(float(row["both_delta"])),1e-9)

    def test_pressure_sensitivity_coverage(self):
        rows = read(RAYS/"red-audit.csv")
        available = [r for r in rows if r["trial_drive"]]
        self.assertEqual(available,rows[:76])
        flips = [int(r["step"]) for r in available if float(r["original_drive"])>0>float(r["trial_drive"])]
        self.assertEqual(flips,list(range(33,77)))

    def test_pulse_convergence(self):
        rows = read(RAYS/"pulse.csv")
        for t in (0.25,0.5,0.75,1.0):
            subset = [r for r in rows if float(r["t"])==t and int(r["steps"])==4*int(r["n"])]
            self.assertEqual([int(r["n"]) for r in subset],[16,32,64,128,256])
            errors = [float(r["volume_l1"]) for r in subset]
            self.assertTrue(all(a>b for a,b in zip(errors,errors[1:])))
