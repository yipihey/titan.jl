"""Guard the difference between a trial with shared physics and an exact restart."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from check_managed_trial import handoff, stage_work, targets
from check_trial_window import interpolate, windows
from cloud_common_time import time
from cloud_prefix import continuation_step, file_digest


def row(low):
    return dict(time_s=2.0**47,time_lo_s=low)


class Trial(unittest.TestCase):
    def test_unprorated_warm_window(self):
        states = [dict(row(i/1024),step=i+7) for i in range(5)]
        start,end = time(row(0.5/1024)),time(row(3.25/1024))
        self.assertEqual(windows(states,start,end),(("contained",1,3),("covering",0,4)))
        self.assertEqual(windows(states,time(states[1]),time(states[3])),
                         (("contained",1,3),("covering",1,3)))
        values = [dict(F_1=[-2.*i,1.]) for i in range(5)]
        self.assertEqual(interpolate(states,values,end),({"F_1":[-6.5,1.]},(10,11,0.25)))
        with self.assertRaisesRegex(ValueError,"complete warm step"):
            windows(states,start,time(row(1.5/1024)))
        with self.assertRaisesRegex(ValueError,"No common clock"):
            interpolate(states,values,time(row(-1/1024)))

    def test_held_field_counts(self):
        row = dict(mode="trbdf2",rejected_newton="0",rejected_error="0",gmres="125",accepted=125,newton="23",
                   h2_transfers="5",h2_reuses="1")
        stages = [dict(stage="midpoint",solves="13",newton="16"),
                  dict(stage="endpoint",solves="4",newton="7")]
        self.assertEqual(stage_work(row,stages)["held_repeats_min"],13)
        retry = dict(row,rejected_newton="1",h2_transfers="10")
        self.assertEqual(stage_work(retry,stages)["held_repeats_min"],8)
        self.assertEqual(stage_work(dict(row,h2_transfers="19"),stages)["held_repeats_min"],0)
        other = stage_work(dict(row,newton="51",gmres="284"),stages)
        self.assertEqual((other["other_newton"],other["other_gmres"]),(28,159))
        with self.assertRaisesRegex(ValueError,"transfer accounting"):
            stage_work(dict(row,h2_transfers="2"),stages)

    def test_same_high_word_is_insufficient(self):
        a,b,c,d = map(row,(0,.001,.002,.003))
        with self.assertRaisesRegex(ValueError,"No common"):
            targets([a,b],[a,c])
        self.assertEqual(targets([a,b,c],[a,b,d]),(time(b),time(c)))
        with self.assertRaisesRegex(ValueError,"Different initial"):
            targets([a,b,c],[b,c])

    def test_handoff(self):
        with TemporaryDirectory() as d:
            parent,trial = [Path(d)/name for name in ("run","trial")]
            state = Path("ck/ck_000000007.h5")
            for root in (parent,trial):
                (root/"ck").mkdir(parents=True)
                (root/state).write_bytes(b"checkpoint")
                for f in ("config.toml","boundary.toml","Manifest.toml"):
                    (root/f).write_bytes(b"same")
            original = parent/"provenance.json"
            a = dict(args=["run","z19"],git="old",files={"src/IO.jl":"one"},
                     julia="1.12.6",threads="1",patch_sha256=sha256(b"").hexdigest())
            original.write_text(json.dumps(a))
            b = dict(a,args=["branch"],git="new",files={"src/IO.jl":"two"},
                     parent_provenance_sha256=file_digest(original),
                     parent=dict(step=7,file=state.name,sha256=file_digest(parent/state)))
            meta = trial/"provenance.json"
            meta.write_text(json.dumps(b))
            with patch("check_managed_trial.subprocess.run") as diff:
                self.assertEqual(handoff(parent,trial),(7,["src/IO.jl"]))
                diff.assert_called_once_with(["h5diff","-q",parent/state,trial/state],check=True)
                with self.assertRaisesRegex(ValueError,"parent or solver"):
                    continuation_step(parent,trial)
                for bad in ({"threads":"2"},{"files":{"data/table":"changed"}},
                            {"patch_sha256":"dirty"},{"parent_provenance_sha256":"wrong"}):
                    meta.write_text(json.dumps(dict(b,**bad)))
                    with self.assertRaises(ValueError):
                        handoff(parent,trial)
                meta.write_text(json.dumps(b))
                (trial/"config.toml").write_bytes(b"changed")
                with self.assertRaisesRegex(ValueError,"config.toml"):
                    handoff(parent,trial)


if __name__=="__main__":
    unittest.main()
