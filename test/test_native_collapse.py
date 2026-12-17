"""Regression checks for accepted-stage quadrature and numerical vetoes."""
import math
import unittest

from native_collapse import verify_lines


class LineEnergy(unittest.TestCase):
    def setUp(self):
        self.stages = [dict(escaped_erg_s=3.,held_erg_s=4.,thermal=1e-8,relative=1e-9),
                       dict(escaped_erg_s=2.,held_erg_s=2.,thermal=1e-7,relative=1e-8)]
        # The two coefficients reduce to 1/sqrt(2) and its complement.
        mid = 1/math.sqrt(2)
        self.energy = dict(h2_escaped_erg=2*(2+mid),h2_held_erg=2*(2+2*mid))

    def test_quadrature(self):
        self.assertEqual(verify_lines(self.stages,self.energy,2,1e-6),1e-7)
        with self.assertRaises(ValueError):
            verify_lines(self.stages[::-1],self.energy,2,1e-6)
        with self.assertRaises(ValueError):
            verify_lines(self.stages,self.energy,4,1e-6)

    def test_bad_energy_or_defect(self):
        for field in self.energy:
            with self.assertRaises(ValueError):
                verify_lines(self.stages,{**self.energy,field:math.nan},2,1e-6)
        for field in ("relative","thermal"):
            for bad in (math.inf,math.nan,-1.,1.1e-6):
                with self.assertRaisesRegex(ValueError,"Unconverged"):
                    verify_lines([dict(self.stages[0],**{field:bad}),self.stages[1]],
                                 self.energy,2,1e-6)


if __name__=="__main__":
    unittest.main()
