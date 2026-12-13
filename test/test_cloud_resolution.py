import math
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_resolution import resolution
from force_window import G


def shells(r=(0.,2.,3.),mach=(.25,.5),u=(0.,-2.,-2.)):
    state = dict(r=r,u=u,rho=[1.,4.])
    return list(resolution(9,SimpleNamespace(state=state,frame=dict(cv_mach=mach))))


class CloudResolution(unittest.TestCase):
    def test_local_wavelength_and_nonuniform_grid(self):
        inner, outer = shells()
        self.assertEqual((inner["peak"],outer["peak"]),(0,1))
        self.assertEqual(inner["cs_cm_s"],4.)
        self.assertAlmostEqual(inner["jeans_cm"],4*math.sqrt(math.pi/G))
        self.assertEqual(inner["jeans_cm"],2*outer["jeans_cm"])
        self.assertEqual(inner["jeans_over_dr"],outer["jeans_over_dr"])

    def test_missing_speed_or_mach_and_invalid_grid(self):
        for rows in (shells(u=(0.,0.,1.)),shells(mach=(0.,.5)),shells(mach=(math.nan,.5))):
            self.assertIsNone(rows[0]["jeans_over_dr"])
            self.assertIsNotNone(rows[1]["jeans_over_dr"])
        for r in ((1.,2.,3.),(0.,2.,2.),(0.,2.)):
            with self.assertRaises(ValueError):
                shells(r=r)
