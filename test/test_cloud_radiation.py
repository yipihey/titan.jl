import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_cloud_radiation import B, C, GAMMA, balance


def stage(energy, old, fraction, residual):
    # Unit volume, area and duration. Use the solver's signed BDF history.
    storage = (energy-old)/fraction
    return dict(E=energy,old_erg=old,stage_s=fraction,volume_cm3=1.,area_cm2=1.,
                storage=storage,loss=residual-storage,residual=residual)


class RadiationBudget(unittest.TestCase):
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
