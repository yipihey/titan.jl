from math import fsum
from random import Random
import unittest

from retarded import RadialHistory, emitted


class RadialTests(unittest.TestCase):
    def test_delayed_ramp(self):
        # Rise from 0 to 4 in two seconds and then abruptly turn down.
        history = RadialHistory([1.,2.,4.],[0.,0.],[0.,0.,0.])
        self.assertEqual(history.advance(2.,[4.,0.,0.]),([3.,1.],0.))
        self.assertEqual(history.advance(3.,[0.,0.,0.]),([2.,4.],0.))
        self.assertEqual(history.advance(10.,[0.,0.,0.]),([0.,0.],6.))
        self.assertEqual(len(history.records),1)

    def test_volume_emission(self):
        # At t=1 in a unit sphere, a photon born at x exits if born before x.
        # For source 2t the escaped fraction is integral 3x^4 dx = 3/5.
        h = RadialHistory([0.,1.],[0.],[0.,0.])
        stored,out = h.advance(1.,[0.,2.])
        self.assertAlmostEqual(out,3/5)
        self.assertAlmostEqual(stored[0],2/5)
        self.assertEqual(emitted(0.,1.,0.,2.,0.,1.,2.,3.),0.)

    def test_shell_and_time_subdivision(self):
        def run(grid,volume,steps):
            h = RadialHistory(grid,[0.]*len(volume),[1.,*volume])
            outputs = []
            for t in steps:
                stored,out = h.advance(t,[1+t,*[(1+t)*v for v in volume]])
                outputs.append(out)
            return fsum(stored),fsum(outputs)
        for a,b in zip(run([1.,3.],[26.],[1.5]),run([1.,2.,3.],[7.,19.],[.3,.5,1.5])):
            self.assertAlmostEqual(a,b)

    def test_downstream_emission(self):
        h = RadialHistory([1.,2.,3.],[0.,0.],[0.,0.,1.])
        stored,faces = h.advance(10.,[0.,0.,1.],faces=True)
        self.assertEqual(faces[:2],[0.,0.])
        self.assertEqual(stored[0],0.)
        self.assertAlmostEqual(stored[1]+faces[2],10.)

    def test_balance(self):
        rng = Random(614)
        p = [1.,0.,0.,0.]
        old = [1.,3.,2.]
        h = RadialHistory([1.,1.5,3.,7.],old,p)
        for i in range(80):
            dt = 10**rng.uniform(-2,1)
            q = [rng.random() for _ in p]
            new,out = h.advance(h.t+dt,q)
            self.assertTrue(min(*new,out)>=0)
            self.assertAlmostEqual(fsum(new)+out,fsum(old)+dt*fsum(p+q)/2,places=11)
            old,p = new,q
        with self.assertRaises(ValueError):
            h.advance(h.t,p)
