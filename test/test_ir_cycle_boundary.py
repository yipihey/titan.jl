"""Analytic tests for the exterior characteristic integration."""
import math
import unittest

from check_ir_cycle_boundary import beam, crossing, effective, flux, Segment, Slab


class TestFlight(unittest.TestCase):
    def test_turn_and_absorb(self):
        # Ring two turns in shell two. The inner gain must never act.
        disk={(2,2,d):Segment(1.,4.,3.,0.,2.) for d in (0,1)}
        cells={2:(.5,1.,99.)}
        for dt in (.5,1.5,3.):
            a,b=beam(disk,[Slab(dt,cells,{})],2,3,2,1,1.)
            incident=4. if dt<2 else 1.
            for got in (a,b):
                self.assertAlmostEqual(got,2+(incident-2)*math.exp(-.5*min(dt,2)))
        self.assertEqual(beam(disk,[Slab(.25,{2:(0.,0.,1.)},{})],2,3,2,1,1.),(4.,4.5))

    def test_two_distinct_crossings(self):
        # All 2.0 units of flight pass through shell 3 then shell 2
        # backwards. The inner gain is sampled in the first slab, the
        # next one in the second. No intensity at t=0 survives.
        disk={(k,1,1):Segment(1.,9.,9.,0.,0.) for k in (2,3)}
        slabs=[Slab(1.,{2:(0.,0.,2.),3:(0.,0.,11.)},{(2,1):3.}),
               Slab(1.5,{2:(0.,0.,13.),3:(0.,0.,5.)},{(2,1):17.})]
        self.assertEqual(beam(disk,slabs,2,4,1,1,0.),(30.,30.))

    def test_material_change(self):
        seg=Segment(4.,7.,7.,0.,0.)
        slabs=[Slab(.5,{2:(0.,4.,1.)},{}),Slab(.25,{2:(2.,0.,1.)},{})]
        for d in (0,1):
            got=beam({(2,1,d):seg},slabs,2,2+d,1,d,0.)
            for x in got:
                self.assertAlmostEqual(x,9*math.exp(-.5))

    def test_uniform_bath(self):
        cells={k:(1.,3.,1.) for k in (2,3)}
        disk={(k,j,d):Segment(1.,3.,3.,1.,3.) for k in cells for j in range(1,k+1) for d in (0,1)}
        for t in (.2,1.4,6.):
            self.assertEqual(flux(disk,[0.,1.,2.,3.],[Slab(t,cells,{(2,1):3.})],2,3,3.),(0.,0.))

    def test_crossed_schedules(self):
        medium=[Slab(.5,{"x":i},{}) for i in (1,2)]
        boundary=[Slab(t,{},{"y":i}) for i,t in enumerate((.25,.75))]
        result=crossing(medium,boundary)
        self.assertEqual([(s.width,s.cells["x"],s.beams["y"]) for s in result],
                         [(.25,1,0),(.25,1,1),(.5,2,1)])
        with self.assertRaises(AssertionError):
            crossing(medium,boundary[:1])

    def test_projection(self):
        # A positive relative shift adds a positive term to the equation.
        self.assertEqual(effective(2.,3.,1.,.75,1.,.5,True),(0.,5.,.75))
        self.assertEqual(effective(2.,3.,1.,.75,1.,.5,False),(2.,5.,.75))


if __name__=="__main__":
    unittest.main()
