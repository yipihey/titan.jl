import csv
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from compare_graded_window import compare,rows

DATA = ROOT/"docs/verification/graded-transfer/profile/allocations/window"
CONTROL = DATA/"control.csv"
CANDIDATE = DATA/"candidate.csv"
WORKER = DATA.parent/"live.csv"


class GradedWindow(unittest.TestCase):
    def test_paired(self):
        result = compare(CONTROL,CANDIDATE,WORKER)
        self.assertEqual(result["first_warm_step"],421)
        self.assertEqual(result["last_step"],423)
        self.assertAlmostEqual(result["physical_s"],13917059.071055755)
        self.assertEqual(result["control_bytes"],result["candidate_bytes"])
        self.assertAlmostEqual(result["candidate_s"],300.339898542)
        for row in rows(DATA/"conservation.csv")[1:]:
            self.assertLess(abs(float(row["imbalance"])/float(row["flux_work"])),5.72e-9)
            self.assertLess(abs(float(row["h2_held_erg"])/float(row["h2_escaped_erg"])-1),8.82e-11)

    def test_reject_mismatches(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"changed.csv"
            for key,bad in [("step","424"),("start_sha","other"),("end_sha","other"),
                            ("dt_next","1"),("transfers","0"),("gmres","2"),
                            ("compile_s","1"),("wall_s","nan"),("warmup","true")]:
                with self.subTest(key=key):
                    records = rows(CANDIDATE)
                    records[1][key] = bad
                    with path.open("w") as out:
                        writer = csv.DictWriter(out,fieldnames=records[0])
                        writer.writeheader()
                        writer.writerows(records)
                    with self.assertRaises(ValueError):
                        compare(CONTROL,path,WORKER)

    def test_pivot_storage(self):
        result = compare(CANDIDATE,DATA/"pivots.csv",WORKER)
        self.assertEqual(result["control_bytes"]-result["candidate_bytes"],345639712)
        self.assertAlmostEqual(result["candidate_s"],305.684537459)
