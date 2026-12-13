import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_cloud_shell import line_profile, profiles


class LineProfile(unittest.TestCase):
    def test_continuation_uses_verified_origin(self):
        with patch("check_cloud_shell.continuation_step",return_value=27) as join, \
                patch("check_cloud_shell.snapshot") as read:
            with self.assertRaisesRegex(ValueError,"precedes"):
                list(profiles("child",[26],parent="parent"))
            join.assert_called_once_with("parent","child")
            read.assert_not_called()
            read.return_value.state = {"r":[0.,2.]}
            read.return_value.frame = {"h2_line_net":[1.]}
            self.assertEqual(next(profiles("child",[27],parent="parent"))["step"],27)
            read.assert_called_once_with("child",27,initial_root="parent")
        with patch("check_cloud_shell.continuation_step",side_effect=ValueError("wrong parent")):
            with self.assertRaisesRegex(ValueError,"wrong parent"):
                list(profiles("child",[28],parent="other"))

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
