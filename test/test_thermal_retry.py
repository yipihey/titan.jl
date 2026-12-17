import unittest

from check_thermal_retry import measure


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

    def test_detect_corruption(self):
        for data in (dict(closed="false"),dict(gas="2"),dict(k="2"),
                     dict(theta="1"),dict(row3="2")):
            with self.subTest(**data),self.assertRaises(ValueError):
                self.gate(**data)


if __name__=="__main__":
    unittest.main()
