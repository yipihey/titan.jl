import unittest
from math import log, nan
from check_nested_pulse import core_response
from check_pulse_drive import critical, fixed_gas, numerator


class PressureOffset(unittest.TestCase):
    def test_rounded_adiabat(self):
        from check_cloud_stress import single
        for jump in (-0.1,0.,0.1):
            rho=[-20.123,-20.123+jump]
            temp=[2.17,2.17+2*jump/3]
            value,error=fixed_gas(dict(logrho=list(map(single,rho)),logT=list(map(single,temp))),0)
            self.assertLessEqual(abs(value),error)

    def test_crossing(self):
        # Gas pressures 1 and 3 with an offset of 1 give a ratio of 2.
        gamma=5/3
        h=log(2)/gamma
        for sign,left,right in ((1,1,3),(-1,3,1)):
            args=(sign*h,left,right,gamma)
            self.assertAlmostEqual(critical(*args),1)
            self.assertAlmostEqual(numerator(*args,1),0)
            self.assertLess(sign*numerator(*args,0),0)
            self.assertGreater(sign*numerator(*args,2),0)

    def test_no_unique_physical_crossing(self):
        for h,outer in ((0,1),(0,3),(1,0.5),(1,1)):
            self.assertIsNone(critical(h,1,outer,5/3))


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
