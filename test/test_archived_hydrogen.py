"""Recheck the archived fixed-state hydrogen comparisons without checkpoints."""
import csv
import math
from pathlib import Path
import unittest

VERIFY = Path(__file__).resolve().parents[1] / "docs" / "verification"
COLD = VERIFY / "cold-hydrogen"
CLOUD = VERIFY / "continuum/gain/coupled/long/chemistry/dissociation/acoustic/contrast/early/cost/radiation/cloud/buoyancy/drivers/detachment/evolution/end128"
WARM_STEPS = (1, 19, 33, 41, 64, 99, 105, 108, 120, 140, 147)
COLD_STEPS = (1, 19, *range(33, 45), 48, 64, 128)


def records(path, *keys):
    table = {}
    with path.open() as file:
        for row in csv.DictReader(file):
            values = {k: v if k == "shape" else float(v) for k, v in row.items()}
            key = tuple(values[k] for k in keys)
            if key in table or not all(math.isfinite(v) for k, v in values.items() if k != "shape"):
                raise ValueError(f"Invalid record {path} {key}")
            table[key] = values
    return table


class ArchivedHydrogen(unittest.TestCase):
    def test_original_fields(self):
        group = records(CLOUD / "groups.csv", "step", "zone", "group")
        for name, first, steps in (("atomic", 83, COLD_STEPS), ("fit1", 1, WARM_STEPS),
                                   ("fit83", 83, WARM_STEPS)):
            data = records(COLD / (name + ".csv"), "step", "zone", "band")
            self.assertEqual(len(data), len(steps)*2*8)
            for step in steps:
                for zone in (first, first+1):
                    rows = [data[step, zone, b] for b in range(1, 7)]
                    full = data[step, zone, -1]
                    self.assertEqual(data[step, zone, 0]["E"], 0)
                    self.assertTrue(math.isclose(math.fsum(r["E"] for r in rows), full["E"],
                                                 rel_tol=6*math.ulp(1.)))
                    if name == "atomic":
                        for b, row in enumerate(rows, 1):
                            stored = group[step, zone, b]
                            for k in ("T", "rho", "E"):
                                self.assertEqual(row[k], stored[k])
                        self.assertEqual(full["second"], group[step, zone, 2]["H"])

    def test_fixed_energy(self):
        for suffix, original, zone, steps in (("", "atomic", 83, (33, 41, 128)),
                                              ("1", "fit1", 1, WARM_STEPS),
                                              ("83", "fit83", 83, WARM_STEPS)):
            controls = records(COLD / (original + ".csv"), "step", "zone", "band")
            data = records(COLD / ("bands" + suffix + ".csv"), "step", "bins", "shape")
            self.assertEqual(len(data), len(steps)*18)
            for step in steps:
                for count in (1, 2, 3, 5, 9, 17, 33, 65, 129):
                    gas, bath = (data[step, count, s] for s in ("gas", "bath"))
                    self.assertEqual(gas["without_ir"], bath["without_ir"])
                    for row in (gas, bath):
                        self.assertEqual(row["T"], controls[step, zone, 1]["T"])
                        self.assertLessEqual(abs(row["energy_error"]), count*math.ulp(1.))
                    if count == 1:
                        for k in ("alpha", "lines", "net"):
                            self.assertEqual(gas[k], bath[k])
