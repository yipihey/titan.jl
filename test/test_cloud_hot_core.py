import unittest
from cloud_hot_core import inventory


class Inventory(unittest.TestCase):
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
