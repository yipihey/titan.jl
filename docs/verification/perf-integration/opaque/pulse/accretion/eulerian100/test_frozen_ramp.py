import math
import unittest

from frozen_ramp import compare, project, ramp
from spacing import H, profile


class FrozenRampTests(unittest.TestCase):
    def setUp(self):
        self.r = [math.exp(H*(j-144)*(1 if j<=144 else 4)) for j in range(161)]
        self.data = profile(self.r, .01)

    def test_exact_infall(self):
        for n in (1,4,8):
            new = ramp(self.r,n)
            ref = profile(new,.01)
            actual = project(self.data,new,"infall")
            for a,b in zip(actual,ref):
                for x,y in zip(a,b):
                    self.assertTrue(math.isclose(x,y,rel_tol=1e-12))
            for i,x in enumerate(new):
                if x == self.r[i]:
                    self.assertEqual(actual[0][i],self.data[0][i])
                    self.assertEqual(actual[2][i],self.data[2][i])

    def test_shared_flux(self):
        rows = list(compare(self.data,ramp(self.r,4)))
        self.assertEqual(len(rows),11)
        self.assertEqual(len({row[2] for row in rows}),1)

    def test_wrong_grid(self):
        with self.assertRaisesRegex(ValueError,"pilot grid"):
            list(compare(self.data,ramp(self.r,2)))

    def test_reversal(self):
        self.data[2][144] = 1.
        with self.assertRaisesRegex(ValueError,"inward flow"):
            project(self.data,ramp(self.r,4),"local")
