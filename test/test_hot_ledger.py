"""Regression tests for compensated continuum rows and both energy zeros."""
import math
import unittest

from check_hot_ledger import density_change, group_budget
from check_envelope_energy import in_both_references
from compare_cloud_states import shell_volume


class HotLedger(unittest.TestCase):
    def test_mass_tail(self):
        a = dict(rho=[1.],r=[0.,1.])
        b = dict(a,rho_lo=[2**-58])
        self.assertEqual(density_change(a,b),shell_volume(0.,1.)*2**-58)
        self.assertEqual(density_change(a,b),-density_change(b,a))
        with self.assertRaises(ValueError):
            density_change(a,dict(a,rho_lo=[]))

    def setUp(self):
        self.a = {"r":list(range(102)),"E":[1.]*606,"radiation_lo":[0.]*606}
        self.b = {key:values.copy() for key,values in self.a.items()}
        self.cells = [dict(k=k,g=g,tr=0.,bdf=0.,change=0.)
                      for k in range(1,102) for g in range(1,7)]
        self.budget = dict(signed_erg=0.,absolute_erg=0.)

    def audit(self):
        return group_budget(self.cells,self.budget,self.a,self.b)

    def test_sub_spacing_update_all_groups(self):
        for i in range(6):
            self.b["radiation_lo"][i] = math.ulp(1.)/4
            self.assertEqual(self.b["E"][i]+self.b["radiation_lo"][i],1.)
            with self.assertRaisesRegex(ValueError,"remainder"):
                self.audit()
            self.cells[i]["change"] = shell_volume(0.,1.)*self.b["radiation_lo"][i]
            self.assertEqual(self.audit(),0.)

    def test_cancelling_power(self):
        self.cells[-1].update(tr=4.,bdf=-4.)
        with self.assertRaisesRegex(ValueError,"Reconstruction differs"):
            self.audit()
        self.budget["absolute_erg"] = 8.
        self.assertEqual(self.audit(),8.)
        self.cells.reverse()
        with self.assertRaisesRegex(ValueError,"Missing group"):
            self.audit()

    def test_reference_conversion_with_inflow(self):
        # e'=e-C, C=-5. The box gains 8 g from 6 g entering.
        # With e=3 the two ledger gaps are 3*2 and 8*2.
        self.assertEqual(in_both_references(6.,2.,-5.,False),(6.,16.))
        self.assertEqual(in_both_references(16.,2.,-5.,True),(6.,16.))
        self.assertEqual(in_both_references(-16.,-2.,-5.,True),(-6.,-16.))


if __name__=="__main__":
    unittest.main()
