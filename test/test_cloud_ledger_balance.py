import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ledger_balance import account


class ShellBalance(unittest.TestCase):
    def setUp(self):
        self.p = dict(step=42,dt=1.,dgas=6.,dgrav=-4.,dkin=1.,dturb=0.,drad=2.,
                      gas_row=-7.,gas_storage=6.,momentum=0.,temporal=-1.,
                      gravity=-2.,gravity_boundary=1.)
        self.c = dict(step=42,dE_tot=5.,h2_held_erg=7.,h2_escaped_erg=7.5,imbalance=-2.5)
        self.r = dict(step=42,dt_s=1.,signed_erg=-2.,absolute_erg=4.,centre_group1_erg=1.)
        self.cells = [dict(step=42,k=k,g=g,tr=0.,bdf=0.,tr_storage=0.,bdf_storage=0.,
                           spacing=4.,change=0.,**({"angular":0.} if g==1 else {}))
                      for k in range(1,101) for g in range(1,7)]
        self.cells[0].update(tr=1.,change=2.,tr_storage=2.,angular=1.)
        self.cells[-6].update(bdf=-3.,angular=3.)

    def evaluate(self):
        return account(self.p,self.cells,self.c,self.r)

    def test_signs_and_frozen_shells(self):
        x = self.evaluate()
        self.assertEqual(x["peak_ir_shell"],100)
        self.assertEqual(x["frozen_ir"],-3.)
        self.assertEqual(x["gravity"],-1.)
        self.assertEqual(x["gravity_other"],0.)
        self.assertEqual(x["remainder"],0.)
        self.assertEqual(x["angular_delta"],2.)
        self.assertEqual(x["with_angular_storage"],-0.5)
        self.assertEqual(x["angular_row_abs"],0.)
        self.assertEqual(x["frozen_max_spacings"],0.75)
        self.assertEqual(x["frozen_over_half"],1)

    def test_angular_cancellation(self):
        self.cells[0]["angular"] += 1.
        self.cells[-6]["angular"] -= 1.
        x = self.evaluate()
        self.assertEqual(x["angular_row_gap"],0.)
        self.assertEqual(x["angular_row_abs"],2.)

    def test_rejects_incomplete_or_inconsistent_data(self):
        self.r["signed_erg"] = 2.
        with self.assertRaises(ValueError):
            self.evaluate()
        self.r["signed_erg"] = -2.
        self.cells[2]["angular"] = 5.
        with self.assertRaises(ValueError):
            self.evaluate()
        del self.cells[2]
        with self.assertRaises(ValueError):
            self.evaluate()


if __name__=="__main__":
    unittest.main()
