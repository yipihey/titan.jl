"""Independent arithmetic check for upstream f5335992 diagnostics."""
import csv
from math import exp, expm1, log, sqrt
from pathlib import Path
import unittest

DATA = Path(__file__).resolve().parents[1]/"docs/verification/upstream-front"


class Front(unittest.TestCase):
    def test_ramp(self):
        # In this fixture the energy ratio fully activates attenuation,
        # and both the original and capped slab means are geometric.
        stream = 1-((.5-.1)/.9)**3*(10-15*(.4/.9)+6*(.4/.9)**2)
        lines = (DATA/"limits.txt").read_text().splitlines()
        measured = list(csv.DictReader(lines[:4]))
        self.assertEqual(len(measured),3)
        for row in measured:
            x = float(row["chi"])
            tau = (x-.25)*.1
            t = tau-.1
            ramp = t**3*(10-15*t+6*t*t)
            y = x+ramp*(.25-expm1(-tau)/.1-x)
            self.assertGreater(.25+.1*y,.5)
            G,S = sqrt(.25*y),(.25+.1*y)/1.1
            self.assertLess(S,G)
            self.assertAlmostEqual(G*exp(stream*ramp*log(S/G)),float(row["front"]),places=13)
            self.assertLess(float(row["dfront"]),0.)
            self.assertAlmostEqual(float(row["dfront"]),float(row["central_difference"]),places=9)
        cases = list(csv.DictReader(lines[4:]))
        self.assertEqual(float(cases[0]["balanced"]),sqrt(10.))
        self.assertAlmostEqual(float(cases[-1]["balanced"]),sqrt(1.01))

    def test_sample_counts(self):
        with (DATA/"inputs.csv").open() as f:
            states = {(r["nz"],r["step"]) for r in csv.DictReader(f)}
        self.assertEqual(sum(6*(int(n)-1) for n,_ in states),10560)
        with (DATA/"faces.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows),184)
        self.assertEqual({r["g"] for r in rows},{"3","4"})
        for r in rows:
            self.assertIn((r["nz"],r["step"]),states)
            self.assertNotEqual(float(r["old"]),float(r["new"]))
            self.assertGreaterEqual(float(r["deriv"]),0)
        self.assertAlmostEqual(max(abs(float(r["dacc"])) for r in rows)/1e-17,1.008024868)
