import unittest

from check_thermal_retry import measure
from check_lw_gas_retry import failures


class GasClosure(unittest.TestCase):
    def setUp(self):
        self.call=dict(dt="2",theta="0.5",call="1")
        self.row=dict(**self.call,tol="0.125",phase="before",k="1",combined="true",
                      acoustic="16",temperature="3",gas="1",closed="true",
                      row1="0",row2="4",row3="-2",row4="0",row5="0",row6="0")

    def gate(self,**changes):
        return measure([dict(self.row,**changes)],self.call,1,0.125,"before")

    def test_signed_difference_at_limit(self):
        result=self.gate()
        self.assertEqual(result["failures"],0)
        self.assertEqual(result["ratio"],1)
        self.assertEqual(result["largest_group"],2)
        self.assertEqual(result["group3"],-2)

    def test_uncombined(self):
        result=self.gate(combined="false",gas="3",closed="false")
        self.assertEqual(result["failures"],1)
        self.assertEqual(result["ratio"],3)

    def test_lw_removal_only_changes_combined_row(self):
        # At fixed fields gas = temperature - sum(groups) only when combined.
        row=dict(self.row,temperature="0",row2="0",gas="2",closed="false")
        different=dict(row,k="2",temperature="3",combined="false",gas="3",row3="-3")
        combined=failures([row],self.call,1,0.125)
        self.assertEqual(combined["without_lw"],0)
        both=failures([row,different],self.call,2,0.125)
        self.assertEqual(both["separate"],1)
        self.assertEqual(both["without_lw"],3)
        self.assertFalse(both["tested"])
        self.assertEqual(both["combined_error"],0)

    def test_corrected_profile(self):
        raw=dict(self.row,combined="false",gas="3",closed="false")
        after=dict(raw,phase="after",gas="2",temperature="2")
        gate=failures([raw,after],self.call,1,0.125)
        self.assertTrue(gate["tested"])
        self.assertEqual((gate["before"],gate["ratio"]),(3,2))
        with self.assertRaises(ValueError):
            failures([raw,dict(self.row,phase="after")],self.call,1,0.125)

    def test_detect_corruption(self):
        for data in (dict(closed="false"),dict(gas="2"),dict(k="2"),
                     dict(theta="1"),dict(row3="2")):
            with self.subTest(**data),self.assertRaises(ValueError):
                self.gate(**data)


if __name__=="__main__":
    unittest.main()
