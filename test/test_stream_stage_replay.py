"""Exercise the sparse stage join without a local Julia installation."""
import csv
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from pack_stream_frames import join_stage_replay, rows

BASE = ROOT/"docs/verification/z19-ion-secant/characteristics/coupled/fluence"
TRIAL = BASE/"reference/leg"


def frames():
    return dict(scalars=["step"],frames=[dict(s=[k]) for k in range(73,84)])


class StageReplay(unittest.TestCase):
    def test_sparse(self):
        meta = frames()
        join_stage_replay(meta,TRIAL,BASE/"retries")
        expected = rows(BASE/"retries/fixed/check/work.csv")
        for edge in (0,-1):
            self.assertEqual(meta["frames"][edge]["s"][1:],[None]*10)
        for frame,r in zip(meta["frames"][1:-1],expected,strict=True):
            s = dict(zip(meta["scalars"],frame["s"],strict=True))
            self.assertEqual(s["step"],int(r["step"]))
            for key,field in (("newton","newton"),("gmres","accepted_gmres")):
                self.assertEqual(s["h2_midpoint_"+key]+s["h2_endpoint_"+key],int(r[field]))

    def test_reject_inconsistent(self):
        tests = [("audit/comparison","same_state","false"),("fixed/restart","angular","unknown"),
                 ("fixed/steps","time_lo","0"),("fixed/lines","stage","endpoint"),
                 ("fixed/lines","newton","100"),("fixed/lines","gmres","-1")]
        for file,key,bad in tests:
            with self.subTest(key=key), tempfile.TemporaryDirectory() as tmp:
                path = shutil.copytree(BASE/"retries",Path(tmp)/"trace")
                name = path/(file+".csv")
                data = rows(name)
                data[0][key] = bad
                with name.open("w",newline="") as stream:
                    writer = csv.DictWriter(stream,fieldnames=data[0])
                    writer.writeheader()
                    writer.writerows(data)
                with self.assertRaises(ValueError):
                    join_stage_replay(frames(),TRIAL,path)


if __name__=="__main__":
    unittest.main()
