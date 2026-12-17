import unittest
from cloud_hot_core import inventory, held_work


class Inventory(unittest.TestCase):
    def test_held(self):
        cost=dict(mode="trbdf2",step=204,h2_transfers=5,h2_reuses=2,gmres=253,newton=27)
        pair=[dict(stage="midpoint",step=204,solves=18,newton=21,gmres=95),
              dict(stage="endpoint",step=204,solves=3,newton=6,gmres=29)]
        self.assertEqual(held_work(cost,pair),dict(solves=21,h2_unrefreshed_min=16,
                         gmres=253,outside_gmres=129,requests=7))
        self.assertEqual(held_work(dict(cost,h2_transfers=42),pair)["h2_unrefreshed_min"],0)
        for change in (dict(h2_transfers=1),dict(newton=21),dict(gmres=99),dict(mode="be")):
            self.assertRaises(ValueError,held_work,dict(cost,**change),pair)
        self.assertRaises(ValueError,held_work,cost,pair[::-1])

    def test_volume_and_range(self):
        # Four concentric shells with relative volumes 1,7,19,37.
        gas=dict(r=[0,1,2,3,4],T=[9.,10.,10000.,10001.],rho=[1.]*4,
                 Y_nuc_1=[1.]*4,Y_nuc_2=[0.]*4,x_chem_2=[0.,0.5,0.5,0.25])
        sample=inventory(gas)
        self.assertEqual(sample["outside"],2)
        self.assertEqual(sample["max_xH2_outside"],0.25)
        self.assertAlmostEqual(sample["outside_H2_share"],37/(2*(7+19)+37))
        gas["x_chem_2"]=[0.]*4
        self.assertIsNone(inventory(gas)["outside_H2_share"])
        gas["T"]=[100.]*4
        self.assertIsNone(inventory(gas)["max_xH2_outside"])
        gas["T"][0]=float("nan")
        self.assertRaises(ValueError,inventory,gas)


if __name__=="__main__":
    unittest.main()
