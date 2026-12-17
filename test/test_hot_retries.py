"""Component tests for the hot-core Newton trace."""
import unittest
from check_hot_retries import gas_checks, radiation_budget, isolated, GROUPS, GAMMA, B, C2


class ThermalChecks(unittest.TestCase):
    def test_combined_and_separate_rows(self):
        base=dict.fromkeys(GROUPS,0.)
        base.update(call=3,k=1,acoustic=8.,temperature=10.,g2=9.)
        combined=dict(base,combined="true",gas=1.,passed="true")
        separate=dict(base,combined="false",gas=10.,passed="false")
        def measure(row):
            return gas_checks(iter([row]),3,1,2.,0.25)[0]
        self.assertEqual(measure(combined)[0],0.25)
        self.assertEqual(measure(separate)[0],2.5)
        self.assertEqual(isolated([measure(combined)],2.)["without_g2"],2.5)
        self.assertEqual(isolated([measure(separate)],2.)["without_g2"],2.5)
        self.assertEqual(isolated([measure(combined)],2.)["without_g3"],0.25)
        for change in (dict(gas=0.),dict(passed="false"),dict(k=2),dict(call=4),dict(temperature=float("nan"))):
            self.assertRaises(ValueError,measure,{**combined,**change})

    def test_energy_stages(self):
        a,b=GAMMA*(1+B),C2
        mid=[(0.,1,[0.,1.,0.,0.,0.,0.],True,True)]
        end=[(0.,1,[0.,-1.,0.,0.,0.,0.],False,True)]
        ledger=dict(shell=1,absolute_erg=a+b,gross_erg=a+b,signed_erg=a-b)
        out=radiation_budget(mid,end,1.,ledger)
        self.assertAlmostEqual(out["combined_share"],a)
        self.assertEqual(out["optical_share"],1.)
        self.assertEqual(out["lw_share"],0.)
        for field in ("absolute_erg","gross_erg","signed_erg","shell"):
            self.assertRaises(ValueError,radiation_budget,mid,end,1.,dict(ledger,**{field:0}))


if __name__=="__main__":
    unittest.main()
