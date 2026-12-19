import unittest
from math import nan
from check_nested_pulse import core_response


class CoreResponse(unittest.TestCase):
    def setUp(self):
        self.frame=dict(logrho=[-3,-2,-1,-1,0,1],logT=[2]*6,
                        parcel_drive=[1,1,1,1,1,0],parcel_flux=[0]*6,
                        cv_heat=[0,-2,-4,1,0,-10],h2_line_net=[0,0,0.2,0,0,0])

    def test_fit_excludes_outside_faces_and_shells(self):
        r=core_response(self.frame,5,2)
        self.assertEqual((r["drive_first"],r["drive_last"]),(1,4))
        self.assertEqual((r["rise_first"],r["rise_last"]),(1,2))
        self.assertEqual((r["peak_shell"],r["peak_heat"],r["peak_h2_loss"]),(3,-4,2))

    def test_zero_drive_and_unresolved_density(self):
        self.frame["parcel_drive"][2]=0
        r=core_response(self.frame,5,3)
        for key in ("drive_first","drive_last","rise_first","rise_last"):
            self.assertIsNone(r[key])
        r=core_response(self.frame,5,4)
        self.assertEqual((r["drive_first"],r["rise_first"]),(4,4))

    def test_invalid_probe_or_profile(self):
        for face in (0,5):
            with self.assertRaises(ValueError):
                core_response(self.frame,5,face)
        self.frame["cv_heat"][2]=nan
        with self.assertRaises(ValueError):
            core_response(self.frame,5,2)
