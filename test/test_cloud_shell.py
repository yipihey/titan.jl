import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_cloud_shell import line_profile


class LineProfile(unittest.TestCase):
    def test_volume_weighting_and_sign(self):
        state = {"r":[0.,1.,2.,3.]}
        # Densities of radiated power alone would select shell one.
        rates,index = line_profile(state,{"h2_line_net":[5.,1.,-1.]})
        self.assertEqual(index,2)
        for x,y in zip(rates,(5.,7.,-19.)):
            self.assertAlmostEqual(x/(4*math.pi/3),y)
        self.assertIsNone(line_profile(state,{"h2_line_net":[-1.,0.,-2.]})[1])
        for bad in ([1.,2.],[1.,2.,math.nan]):
            with self.assertRaises(ValueError):
                line_profile(state,{"h2_line_net":bad})
