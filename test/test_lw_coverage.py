"""A missing central comparison requires a non-unit measured weight."""
import csv
import gzip
from pathlib import Path
import tempfile
import unittest

from check_lw_duration import C, history


class CentralCoverage(unittest.TestCase):
    def test_leave_and_reenter(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            coverage,faces = root/"coverage.csv",root/"faces.csv.gz"
            def record(steps):
                with gzip.open(faces,"wt") as f:
                    writer = csv.writer(f)
                    writer.writerow("step face tau bath area flux h left right target gap relative".split())
                    for k in steps:
                        writer.writerow([k,2,0.05,0,1,C,1,1,1,C,0,0])
            header = "step,face,tau,weight,lo,hi\n"
            data = "1,2,0.05,1,0.1,1\n2,2,2,0,0.1,1\n3,2,0.05,1,0.1,1\n"
            coverage.write_text(header+data)
            record([1,3])
            # Legacy archives without a coverage measurement stay strict.
            with self.assertRaises(AssertionError):
                history(faces,[],expected=3)
            def check():
                return history(faces,[],expected=3,coverage=coverage)
            a,b,c = check()
            self.assertEqual(a["flux_erg_s"],C)
            self.assertEqual(c["step"],3)
            self.assertEqual(b["step"],2)
            self.assertTrue(all(v is None for k,v in b.items() if k!="step"))
            for steps in ([1],[1,1,3],[3,1],[1,2,3]):
                record(steps)
                with self.assertRaises(AssertionError):
                    check()
            record([1,3])
            for broken in ("",data.replace("2,2,2,0","2,2,0.05,0"),
                           data.replace("3,2,0.05","3,2,0.06")):
                coverage.write_text(header+broken)
                with self.assertRaises(AssertionError):
                    check()


if __name__=="__main__":
    unittest.main()
