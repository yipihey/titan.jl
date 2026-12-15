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
from stream_series import restart_steps

BASE = ROOT/"docs/verification/z19-ion-secant/characteristics/coupled/fluence"
TRIAL = BASE/"reference/leg"
SAVED = BASE.parent/"restart/through96"


def frames():
    return dict(scalars=["step"],frames=[dict(s=[k]) for k in range(73,84)])


class StageReplay(unittest.TestCase):
    def test_failed_newton_replays(self):
        def joined(root):
            meta = dict(scalars=["step"],frames=[dict(s=[k]) for k in range(73,97)])
            _,note = join_stage_replay(meta,root,BASE/"retries",SAVED/"newton")
            self.assertIn("74–82, 86, 92",note)
            return meta

        with tempfile.TemporaryDirectory() as tmp:
            root = shutil.copytree(SAVED/"leg",Path(tmp)/"trial")
            for k in (86,92):
                shutil.copytree(SAVED/f"checkpoint-{k}",root/f"checkpoint-{k}")
            meta = joined(root)
            with self.assertRaisesRegex(ValueError,"Overlapping"):
                fresh = dict(scalars=["step"],frames=[dict(s=[k]) for k in range(73,97)])
                join_stage_replay(fresh,root,BASE/"retries",SAVED/"newton",SAVED/"newton")
            for frame in meta["frames"]:
                s = dict(zip(meta["scalars"],frame["s"],strict=True))
                k = s["step"]
                if k in (86,92):
                    gm = s["h2_midpoint_gmres"]+s["h2_endpoint_gmres"]
                    self.assertEqual(gm,592 if k==86 else 519)
                elif k>82:
                    self.assertEqual(frame["s"][1:],[None]*10)
            (root/"checkpoint-92/stream.h5").write_bytes(b"wrong")
            with self.assertRaisesRegex(ValueError,"checkpoint"):
                joined(root)

    def test_multiple_restarts(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            path = folder/"resumed_at"
            self.assertEqual(restart_steps(folder,120),[])
            path.write_text("40\n110\n")
            self.assertEqual(restart_steps(folder,120),[40,110])
            for invalid in ("","110 40","40 40","0","120"):
                path.write_text(invalid)
                with self.assertRaises(ValueError):
                    restart_steps(folder,120)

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
