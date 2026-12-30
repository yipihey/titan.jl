import unittest
from unittest.mock import patch

from nested_clock import bracket, common, compare


class NestedClock(unittest.TestCase):
    def test_subspacing(self):
        clocks=[(1.e14,-.001),(1.e14,.003)]
        self.assertEqual(bracket(clocks,(1.e14,0.)),(0,1,.25))
        self.assertEqual(bracket(clocks,clocks[1]),(1,1,0.))
        with self.assertRaises(ValueError):
            bracket(clocks,(1.e14,.004))

    def test_split(self):
        # Use r cubed proportional to zone number. The two daughters
        # have equal volume but a mass ratio of three.
        r=[i**(1/3) for i in range(234)]
        u=list(range(234))
        rho=[1.]*233
        temp=[100.]*233
        x=[0.]*1398
        rho[117]=3.
        temp[117]=200.
        x[6*117+1]=.8
        x[6*117+5]=.2
        with patch("nested_clock.checkpoint",return_value=(None,(r,u,rho,temp,x))):
            profile=common(None,1,233)
        self.assertEqual(len(profile),209)
        self.assertEqual(profile[115][1],116)
        self.assertEqual(profile[116][1],118)
        self.assertEqual(profile[139][1],164)
        self.assertEqual(profile[140][1],165)
        for val,ref in zip(profile[116][2:],(2.,175.,.6,.15),strict=True):
            self.assertAlmostEqual(val,ref)

    def test_boundaries(self):
        profile=[(1.,1.,1.,2.,.3,.4)]*209
        with self.assertRaisesRegex(ValueError,"boundaries"):
            list(compare(profile,profile,[(2.,1.,1.,2.,.3,.4)]*209,.1))


class Curvature(unittest.TestCase):
    def test_asymmetric_brackets(self):
        from nested_curvature import quadratic
        def sample(t):
            return [(10., 2*t*t-3*t+9, 4.)]
        for g in (-1.7,1.8):
            value, = quadratic(sample(0),sample(1),sample(g),.3,g)
            self.assertAlmostEqual(value[1],sample(.3)[0][1])
            self.assertEqual(value[2],4.)
        with self.assertRaises(ValueError):
            quadratic(sample(0),sample(1),sample(.5),.3,.5)
