"""Validate the Run 104 replay and reject altered stage or clock data."""
from pathlib import Path
import tempfile
import unittest

from check_graded_retry import main, stage_check, targets
from test_accretion_retry import REPORT
from verification_csv import rows


ROOT = REPORT/"graded"
RAW = ROOT/"raw"


class GradedRetry(unittest.TestCase):
    def test_archive(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)/"out"
            main(RAW, RAW, out)
            for name in ("work.csv", "comparison.csv"):
                self.assertEqual(rows(ROOT/name),rows(out/name))
        for result in rows(ROOT/"work.csv"):
            self.assertGreater(float(result["min_free"]),0)
            self.assertGreater(float(result["legacy_overshoot"]),0)
            self.assertEqual(int(result["be"]),0)

    def test_clock(self):
        states = rows(RAW/"diagnostics.csv")
        states[2]["time_lo_s"] = "0"
        with self.assertRaises(ValueError):
            list(targets(states,2))

    def test_stage(self):
        first = rows(RAW/"n1/sequence.csv")[0]
        pair = rows(RAW/"n1/audit.csv")[:2]
        stage_check(first,pair)
        for damaged in (pair[:1],pair[::-1],[dict(pair[0],res="0"),pair[1]],
                        [pair[0],dict(pair[1],right="1.01")]):
            with self.assertRaises(ValueError):
                stage_check(first,damaged)

    def test_material_inventory(self):
        first=rows(RAW/"n1/sequence.csv")[0]
        mid,end=rows(RAW/"n1/audit.csv")[:2]
        for edits in (dict(zone="31",low="-1e-9"),dict(low="-1e-9",free="-1e-9"),
                      dict(fraction="1"),dict(fraction="-1e-9"),dict(hd="1.01")):
            with self.subTest(edits=edits),self.assertRaises(ValueError):
                stage_check(first,[dict(mid,**edits),end])
        stage_check(first,[dict(mid,low="0",free="0",fraction="1",hd="1"),end])
