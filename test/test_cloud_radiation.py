import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_radiation import replay, B, C, GAMMA, balance, check, trial_endpoint


def stage(energy, old, fraction, residual):
    # Unit volume, area and duration. Use the solver's signed BDF history.
    storage = (energy-old)/fraction
    return dict(E=energy,old_erg=old,stage_s=fraction,volume_cm3=1.,area_cm2=1.,
                storage=storage,loss=residual-storage,residual=residual)


class RadiationBudget(unittest.TestCase):
    def test_stored_remainders_survive_stage_extrapolation(self):
        tail=2.**-58
        tr=stage(1.,1.,GAMMA,0.)
        end=stage(1.,1.,C,0.)
        for r,lo,increment in ((tr,tail,tail),(end,2*tail,2*tail-(tail+B*tail))):
            storage=increment/r["stage_s"]
            r.update(energy_tail=lo,storage=storage,loss=-storage)
        result=balance(tr,end,1.,1.,1.,1.,1.,tails=(0.,2*tail))
        self.assertEqual(result["measured"],-2*tail)
        self.assertAlmostEqual(result["loss"]/tail,-2.)
        for wrong in (0.,3*tail):
            with self.assertRaises(ValueError):
                balance(tr,end,1.,1.,1.,1.,1.,tails=(0.,wrong))

    def test_linear_decline(self):
        tr = stage(1-GAMMA,1.,GAMMA,0.)
        end = stage(0.,1-GAMMA+B*((1-GAMMA)-1),C,0.)
        result = balance(tr,end,1.,0.,1.,1.,1.)
        self.assertEqual(result["measured"],1.)
        self.assertAlmostEqual(result["loss"],1.)
        self.assertEqual(result["residual_erg"],0.)

    def test_unchanged_state_with_net_loss(self):
        tr = stage(1.,1.,GAMMA,2.)
        end = stage(1.,1.,C,4.)
        result = balance(tr,end,1.,1.,1.,1.,1.)
        self.assertEqual(result["measured"],0.)
        self.assertAlmostEqual(result["residual_erg"],4-math.sqrt(2))
        self.assertEqual(result["residual"],result["loss"])

    def test_signed_history_and_corrupt_rows(self):
        tr = stage(0.,1.,GAMMA,0.)
        end = stage(0.,-B,C,1.)
        self.assertAlmostEqual(balance(tr,end,1.,0.,1.,1.,1.)["residual"],C)
        for name,value in (("old_erg",0.),("E",1.),("loss",0.),("stage_s",1.),("residual",math.nan)):
            with self.subTest(name=name), self.assertRaises(ValueError):
                balance(tr,dict(end,**{name:value}),1.,0.,1.,1.,1.)

    def test_independent_advance_requires_matched_checkpoint(self):
        root = Path("original")
        state = dict(r=[0.,1.], E_1=[2.])
        def load(end, clock):
            with patch("cloud_radiation.read",side_effect=[end,("cfg",5.,state)]), \
                 patch("cloud_radiation.clock",return_value=clock):
                return trial_endpoint(root, Path("trial"), 2, 5., 1., state["r"])
        valid = ("cfg",5.,state)
        self.assertIs(load(valid,(2,5.,1.)), state)
        for bad in (("other",5.,state),("cfg",4.,state),("cfg",5.,dict(r=[0.,2.]))):
            with self.assertRaisesRegex(ValueError,"endpoint"):
                load(bad,(2,5.,1.))
        with self.assertRaisesRegex(ValueError,"endpoint"):
            load(valid,(2,5.,math.nextafter(1.,0.)))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"trial.csv"
            path.write_text("step,last_mask,independent_trial\n2,false,true\n2,false,true\n")
            with patch("cloud_radiation.fixed_steps",return_value=[(2,4.,5.,1.,state,state,None)]):
                with self.assertRaisesRegex(ValueError,"interchanged"):
                    list(check(root,path))

    def test_pinned_checkpoint_pair(self):
        import hashlib
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"ck").mkdir()
            manifest, stages = root/"prefix",root/"radiation.csv"
            stages.write_text("selected stages")
            files = ["config.toml","boundary.toml","Manifest.toml","provenance.json",
                     "ck/ck_000000001.h5","ck/ck_000000002.h5"]
            for name in files:
                (root/name).write_text(name)
            manifest.write_text("".join(hashlib.sha256(name.encode()).hexdigest()+"  "+name+"\n" for name in files))
            with patch("cloud_radiation.check",return_value=[dict(step=2)]):
                self.assertEqual(replay(root,manifest,stages)["rows"],[dict(step=2)])
                for name in files:
                    with self.subTest(name=name), self.assertRaisesRegex(ValueError,"differs"):
                        (root/name).write_text("changed")
                        replay(root,manifest,stages)
                    (root/name).write_text(name)
