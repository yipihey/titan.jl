import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_hd_thermal import extent, janaf


class ThermalExchange(unittest.TestCase):
    def test_known_extents(self):
        # Every initial state reaches H = D = H2 = HD = 2 at K = 1.
        for q in (0,1,-1):
            self.assertEqual(extent(1,2-q,2+q,2+q,2-q),q)
        # Rounding 1+q and 2-q can give exact balance one ulp early.
        self.assertAlmostEqual(extent(4,1,2,2,1),1,delta=math.ulp(1.))

    def test_deuterium_trace(self):
        H,D,H2,HD = 1e14,1e9,4e14,2e10
        q = extent(2,H,D,H2,HD)
        self.assertTrue(-HD<q<0)
        self.assertAlmostEqual(((H+q)/(H2-q))*((HD+q)/(D-q)),2)
        self.assertEqual(D-q+(HD+q),D+HD)

    def test_invalid_inputs(self):
        for value in (-1,0,math.nan,math.inf):
            for i in range(5):
                args = [1]*5
                args[i] = value
                with self.assertRaises(ValueError):
                    extent(*args)
        with self.assertRaises(ValueError):
            extent(1,1e200,1e200,1e200,1e200)

    def test_janaf_direction_and_units(self):
        row = dict(T_K=2000,H_G=106.760,H_logK=-2.788,H2_G=0,H2_logK=0,
                   D_G=108.155,D_logK=-2.825,HD_G=-11.505,HD_logK=0.300)
        t,delta,logk = janaf(row)
        self.assertEqual(t,2000)
        self.assertAlmostEqual(delta,-12900)
        self.assertAlmostEqual(logk,0.337)
        with self.assertRaises(ValueError):
            janaf(dict(row,HD_logK=0.310))


if __name__=="__main__":
    unittest.main()
