import unittest
from math import pi

from compare_flux import compare, integral


class FluxTests(unittest.TestCase):
    def test_sign_reversal(self):
        self.assertEqual(integral([0,4],[-3,1]),-4)
        self.assertEqual(integral([0,4],[-3,1],True),5)

    def test_distinct_clocks(self):
        def history(factor, pairs):
            solver = {"chemistry_rtol_factor":factor} if factor != 1 else {}
            return ({"solver":solver}, [0,2], (0,0), (2,0),
                    [(t,[0,x],[0,2*x]) for t,x in pairs])
        ref = history(1,[(0,1),(2,3)])
        trial = history(4,[(0,1),(1,3),(2,3)])
        ir,second = compare(ref,trial,"trial")
        self.assertEqual(ir["face"],2)
        self.assertEqual(ir["endpoint_delta"],0)
        self.assertAlmostEqual(ir["delta_erg"],16*pi)
        self.assertEqual(ir["l1_fraction"],0.25)
        self.assertAlmostEqual(second["l1_erg"],32*pi)
        with self.assertRaises(ValueError):
            list(compare(ref,ref,"trial"))
        with self.assertRaises(ValueError):
            list(compare(ref,trial[:3]+((2,0.01),trial[4]),"trial"))


if __name__ == "__main__":
    unittest.main()
