"""Provenance, two-part clocks and storage in the same accepted shell."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ir_audit import attach_storage


class Storage(unittest.TestCase):
    def test_match(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"angular.csv"
            row = dict(prefix_sha256="pin",step=1,time_s=5.,time_lo_s=2**-60,dt_s=2.,solver_excess=0.1)

            def attach(**changes):
                record = dict(prefix_sha256="pin",step=1,time_s=5.,time_lo_s=2**-60,dt_s=2.,
                              energy2_B=.1,angular2_B=.3,gap2_B=-.2)
                with path.open("w") as f:
                    writer = csv.DictWriter(f,fieldnames=record)
                    writer.writeheader()
                    writer.writerow({k:"pin" if k=="prefix_sha256" else 0 for k in record})
                    writer.writerow({**record,**changes})
                trial = row.copy()
                attach_storage([trial],path)
                return trial

            self.assertEqual(attach(),dict(row,angular_excess=.3,storage_gap=-.2))
            for bad in (dict(time_lo_s=0),dict(dt_s=3),dict(step=2),dict(prefix_sha256="other"),
                        dict(energy2_B=.100001),dict(angular2_B="nan"),dict(gap2_B=.2)):
                with self.assertRaises(ValueError):
                    attach(**bad)


if __name__=="__main__":
    unittest.main()
