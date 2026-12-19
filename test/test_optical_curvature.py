"""Analytic checks on the thin-shell time indicator, independent of Run 104."""
from math import pi
import unittest

from check_optical_curvature import Incident, interval, replay, stored
from cloud_curvature import GAMMA, curvature
from optical_transport import Linear, Shell


class CurvatureTest(unittest.TestCase):
    times = [0.,0.5,1.25,2.,4.]

    def series(self,f):
        return Linear(self.times,[f(t) for t in self.times])

    def test_incident_integral(self):
        # E = 1+t³ and v = 1+t. Supply dU/dt by adjusting incoming power.
        cell = Shell(1.,2.,self.series(lambda t:1+t),self.series(lambda t:1.),0.)
        area = 4*pi*cell.outer**2
        energy = [1+t**3 for t in self.times]
        right = [area*(1+t)*(1+t**3) for t in self.times]
        left = [l+3*t*t*cell.volume-1 for t,l in zip(self.times,right)]
        curve = Incident(cell,energy,left,right)
        for t in (0.,0.1,0.5,1.75,2.,3.5,4.):
            self.assertAlmostEqual(curve(t)/area,(1+t)*(1+t**3),places=12)
            self.assertAlmostEqual(curve.integral(t)/area,t+t*t/2+t**4/4+t**5/5,places=12)
        self.assertRaises(ValueError,Incident,cell,energy,[0.]*5,[5000.]*5)

    def test_storage(self):
        # The first shell stores one second of a rising boundary signal,
        # the second stores the previous half-second, with no local source.
        wave = self.series(lambda t:1+t)
        cells = [Shell(i,i+1,self.series(lambda t:i),self.series(lambda t:0.),0.) for i in (1,2)]
        self.assertRaises(ValueError,stored,wave,cells,1.)
        for t in (1.5,1.75,2.,4.):
            self.assertAlmostEqual(stored(wave,cells[:1],t),t+0.5)
            self.assertAlmostEqual(stored(wave,cells,t),0.5*(t-0.25))

    def test_volume_source_residence(self):
        # Uniform spherical emissivity. Initial radiation has left.
        a,b = 1.,3.
        cell = Shell(a,b,self.series(lambda t:1.),self.series(lambda t:7.),100.)
        mean_r = 0.75*(b**4-a**4)/(b**3-a**3)
        for t in (2.,3.,4.):
            self.assertAlmostEqual(stored(self.series(lambda t:2.),[cell],t),
                                   2*(b-a)+7*(b-mean_r),places=12)

    def test_stage_clock(self):
        # Prescribe E = 1+t in a single cell. Its loss rate is U
        # because we choose v=V/A. Then the incoming power is V(2+t).
        cell = Shell(1.,2.,self.series(lambda t:7/12),self.series(lambda t:0.),0.)
        cell.initial = cell.volume
        wave = self.series(lambda t:cell.volume*(2+t))
        for n in (1,2,8):
            states = replay(wave,[cell],parts=n)
            for i,(a,b) in enumerate(zip(self.times,self.times[1:]),1):
                for e,t in zip(states[i,0],(a,a+GAMMA*(b-a),b),strict=True):
                    self.assertAlmostEqual(e,1+t,places=12)

    def test_memory_bound(self):
        cell = Shell(1.,2.,self.series(lambda t:1.),self.series(lambda t:0.),0.)
        other = dict(T=900.,other_E=2.,other_in=4.,other_out=1.)
        e = (1.,1.2,1.5)
        mem,shift,lo,hi = interval(other,cell,e,12*pi,-16*pi,1.,0.01)
        self.assertEqual(mem,0.5)
        self.assertEqual(shift,0.05*3.5)
        self.assertEqual(hi,curvature(e,0.01,shift))
        self.assertEqual(lo,hi/2)
        other["T"] = 2500.
        self.assertRaises(ValueError,interval,other,cell,e,12*pi,16*pi,1.,0.01)


if __name__=="__main__":
    unittest.main()
