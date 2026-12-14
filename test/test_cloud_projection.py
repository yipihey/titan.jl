"""Pair archived Cauchy and scratch directions and reject mismatched trials."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from cloud_projection_compare import comparison
STAGES = ROOT/"docs/verification/z19-gravity-time/retries/stages"


class Projection(unittest.TestCase):
    def test_recompute(self):
        rows = [r for k in ("139","150") for r in comparison(STAGES/k,STAGES/"projection"/k)]
        with (STAGES/"projection/matched.csv").open() as f:
            expected = list(csv.DictReader(f))
        self.assertEqual(len(expected),50)
        self.assertEqual([{k:str(v) for k,v in r.items()} for r in rows],expected)

    def test_mismatched_trial(self):
        with (STAGES/"projection/139/iterations.csv").open() as f:
            original = list(csv.DictReader(f))
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            for field,value in (("iteration",0),("dt",0),("alpha",0),("passed","true"),
                                ("k",0),("masked",-1),("merit0",0)):
                with self.subTest(field=field):
                    with (folder/"iterations.csv").open("w") as f:
                        w = csv.DictWriter(f,fieldnames=original[0].keys())
                        w.writeheader()
                        w.writerow({**original[0],field:value})
                        w.writerows(original[1:])
                    with self.assertRaises(ValueError):
                        list(comparison(STAGES/"139",folder))


if __name__=="__main__":
    unittest.main()
