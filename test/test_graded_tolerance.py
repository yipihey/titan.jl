from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_tolerance import measure,read

root = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock"
data = root/"tolerance"
reference = root/"488"


class Tolerance(unittest.TestCase):
    def test_ledger(self):
        rows = list(measure(data,reference))
        self.assertEqual(len(rows),4)
        for r in rows:
            self.assertAlmostEqual(r["line_delta"]+r["other"],r["imbalance"],places=20)

    def test_changed_schedule_or_control(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/"endpoints.csv").write_bytes((data/"endpoints.csv").read_bytes())
            rows = read(data/"stages.csv")
            for field in ("time_lo_s","tr_chem_g_s","gmres","newton"):
                raw = (data/"stages.csv").read_text()
                value = rows[0][field]
                (folder/"stages.csv").write_text(raw.replace(","+value+",",",0,",1))
                with self.assertRaises(ValueError):
                    list(measure(folder,reference))


if __name__=="__main__":
    unittest.main()
