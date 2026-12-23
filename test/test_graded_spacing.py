"""Validate the geometry screen and force compensation from independent identities."""
import csv
import math
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/quarter/collapse"


def read(path):
    with path.open() as stream:
        return [{k:float(v) for k,v in row.items() if not k.endswith("_sha")}
                for row in csv.DictReader(stream)]


class GradedSpacing(unittest.TestCase):
    def test_join(self):
        rows = read(DATA/"spacing/spacing.csv")
        self.assertEqual({r["core"] for r in rows},{4,14,15,16})
        for n in (4,14,15,16):
            group = [r for r in rows if r["core"]==n]
            self.assertEqual([r["face"] for r in group],list(range(1,n+2)))
            self.assertEqual(group[-2]["r_cm"],rows[3]["r_cm"])
            self.assertEqual(group[-1]["r_cm"],rows[4]["r_cm"])
            self.assertAlmostEqual(group[0]["B"],1.875)
            for j,r in enumerate(group[:n-1],1):
                # Uniform spacing and linear inflow yield this closed form.
                self.assertAlmostEqual(r["B"],1+7/(6*j*j+2))
            if n==15:
                self.assertEqual(round(n/group[-2]["width_ratio"]),n)
                for r in group[-3:]:
                    self.assertLess(abs(r["A"]-1),abs(rows[3]["A"]-1))
                    self.assertLess(abs(r["B"]-1),abs(rows[3]["B"]-1))

    def test_compensation(self):
        records = read(DATA/"spacing/measured.csv")
        steps = [r[k] for r in read(DATA/"core.csv") if r["nz"]==209 for k in ("left","right")]
        self.assertEqual([(r["step"],r["face"]) for r in records],
                         [(s,i) for s in steps for i in range(1,7)])
        for r in records:
            self.assertAlmostEqual(r["homologous"],-r["r_cm"]*r["u_over_r"]**2)
            self.assertTrue(math.isclose(r["inferred_support"]*(-r["gravity"])+r["homologous"],
                                         r["pressure"]+r["transport"]))
        for step in steps:
            group = [r for r in records if r["step"]==step]
            def span(key):
                values = [r[key] for r in group]
                return max(values)-min(values)
            self.assertLess(span("inferred_support"),span("support"))
            self.assertLess(span("u_over_r")/abs(group[-1]["u_over_r"]),8.63e-6)
