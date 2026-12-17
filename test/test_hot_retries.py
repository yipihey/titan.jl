"""Component tests for the hot-core Newton trace."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from check_exchange_install import spectrum
from check_hot_retries import gas_checks, radiation_budget, isolated, GROUPS, GAMMA, B, C2


class ThermalChecks(unittest.TestCase):
    def test_group_identity_and_opposing_stages(self):
        # The only active terms are LW in the last shell. Their signs
        # oppose, so summing first must give the wrong gross residual.
        a,b=GAMMA*(1+B),C2
        ledger=[dict(step=245,dt_s=1.,shell=101,absolute_erg=a+b,gross_erg=a+b,signed_erg=a-b)]
        with TemporaryDirectory() as directory:
            root=Path(directory)
            file=root/"powers.csv"
            with file.open("w") as out:
                print("step,shell,group,tr_erg_s,bdf_erg_s",file=out)
                for k in range(1,102):
                    for g in range(1,7):
                        x=int(k==101 and g==3)
                        print(245,k,g,x,-x,sep=",",file=out)
            measured=spectrum(root,ledger)
            self.assertEqual(measured["g3_absolute_erg"],a+b)
            self.assertEqual(measured["g3_signed_erg"],a-b)
            self.assertEqual(measured["g4_absolute_erg"],0.)
            text=file.read_text()
            for broken in (text.replace("245,1,1,", "245,1,2,"),text+"245,101,6,0,0\n"):
                file.write_text(broken)
                self.assertRaises(ValueError,spectrum,root,ledger)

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
