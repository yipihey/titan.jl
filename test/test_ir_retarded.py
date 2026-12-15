import math
import unittest

from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ir_retarded import Emission, attenuated
from cloud_ir_subdivide import geometry


class TestRetarded(unittest.TestCase):
    def test_interception(self):
        # A pulse of unit duration from a layer at distances 2 to 3.
        # At time 2.5 a triangle of area 1/8 has arrived.
        field=Emission(2)
        path=((1,2.),(0,1.))
        field.append(1.,[1.,0.],[0.,0.])
        self.assertEqual(field.beam(path),(0.,0.))
        for t,energy in [(1.,0.),(.5,.125),(.5,.5),(1.,1.)]:
            field.append(t,[0.,0.],[0.,0.])
            self.assertEqual(field.beam(path),(energy,energy))

    def test_thick_and_vacuum(self):
        self.assertEqual(attenuated(1.,0.,1.,2.),1.5)
        self.assertEqual(attenuated(1.,1e8,0.,1.),1e-16)
        for chi in (0.,.2,1.,8.):
            medium=Emission(1)
            for dt in (.2,.7,.1):
                medium.append(dt,[1.],[chi])
            # At T=1 integrate (1-s) exp(-chi*s) from 0 to 1.
            expected=(chi+math.expm1(-chi))/chi**2 if chi else .5
            lo,hi=medium.beam([(0,.25),(0,1.)])
            self.assertEqual(lo,hi)
            self.assertAlmostEqual(lo,expected)

    def test_cooling_and_absorption_bounds(self):
        # Linearity and the sign reversal of optical depth bounds.
        path=[(0,.3),(0,.9)]
        def solution(scale,history):
            a=Emission(1)
            for q,x in zip((2.,-1.,.5),history,strict=True):
                a.append(.75,[q*scale],[x])
            return a.beam(path)
        lower,upper=solution(1.,[.1,.3,.8])
        self.assertLess(lower,upper)
        self.assertEqual(solution(-1.,[.1,.3,.8]),(-upper,-lower))
        for x in (.1,.2,.7,.8):
            value,ref=solution(1.,[x]*3)
            self.assertEqual(value,ref)
            self.assertLessEqual(lower,value)
            self.assertGreaterEqual(upper,value)

    def test_uniform_sphere(self):
        # The full path length at impact parameter p is 2 sqrt(1-p^2).
        # Integrating the instantaneous transparent flux over the disk
        # gives pi*(t-t^3/12) before the diameter crossing.
        grids=[geometry([0.,1.],n,1) for n in (8,32,128)]
        for t in (.5,1.,2.,3.):
            field=Emission(1)
            field.append(t,[1.],[0.])
            exact=math.pi*(t*t/2-t**4/48 if t<2 else (5+4*(t-2))/3)
            errors=[abs(field.escape(g)[0]-exact) for g in grids]
            self.assertTrue(errors[0]>errors[1]>errors[2])
            self.assertLess(errors[2],exact/128**2)

    def test_emission_envelope(self):
        grid=geometry([0.,.2,1.],2,2)
        field=Emission(2)
        field.append(1.,[.1,2.],[.2,.6])
        field.append(.5,[.3,-.2],[.8,.4])
        low,high=field.escape(grid)
        a,b=field.envelope(grid)
        self.assertTrue(a<low<high<b)
        self.assertEqual(field.escape(grid),(low,high))

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            Emission(1).append(0.,[1.],[0.])
        with self.assertRaises(ValueError):
            Emission(2).append(1.,[1.,2.],[0.,-1.])


if __name__=="__main__":
    unittest.main()
