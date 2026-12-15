"""Algebraic checks for the parcel pressure survey."""
import unittest

from check_parcel_background import summary


class ParcelBackground(unittest.TestCase):
    def test_shared_face(self):
        # Both sides at or above the pressure limit still count just once.
        r = summary(1,[10.,20.,30.],[1.,2.,.1],[3.,-1.])
        self.assertEqual(r["incompatible"],2)
        self.assertEqual(r["exposed_fraction"],1.)
        self.assertEqual(r["hotter_fraction"],.75)
        self.assertEqual(r["peak_face"],1)

    def test_inward_and_isothermal(self):
        r = summary(2,[30.,20.,20.],[.1,.1,1.],[-1.,2.])
        self.assertEqual(r["incompatible"],1)
        self.assertEqual(r["exposed_fraction"],2/3)
        self.assertEqual(r["hotter_fraction"],1/3)
        self.assertEqual(r["coldest"],2)

    def test_no_transport(self):
        r = summary(3,[10.,20.],[2.,1.],[0.])
        self.assertEqual(r["gross_erg_s"],0)
        for key in ("exposed_fraction","hotter_fraction","peak_face"):
            self.assertIsNone(r[key])


if __name__=="__main__":
    unittest.main()
