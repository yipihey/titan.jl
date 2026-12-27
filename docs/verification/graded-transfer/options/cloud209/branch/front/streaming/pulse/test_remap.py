from math import fsum, sqrt, ulp
from random import Random
import unittest

from remap import advance, energy, remap, sampled_exit, cadence
from vacuum import C


class RemapTest(unittest.TestCase):
    def test_tiny_and_large_steps(self):
        for dt in (1e-18,1e-14,0.1,0.8,1.,3.,6.,12.,1e18):
            y,exit_power = remap([1.]*3,[1.,3.,2.],dt,1.,1.)
            self.assertEqual(exit_power,1.)
            self.assertEqual(y,[1.]*3)

    def test_aligned_pulse(self):
        y = [0.]*4
        for j in range(9):
            v = float(j==0)
            y,out = remap(y,[1.]*4,1.,v,v)
            self.assertEqual(out,float(j==4))

    def test_full_flush(self):
        # A ramp from 0 to 8 over 8 s displaces both initially dark
        # cells. The first two seconds of that ramp leave the domain.
        y,out = remap([0.,0.],[2.,4.],8.,0.,8.)
        self.assertEqual(y,[7.,4.])
        self.assertEqual(out,0.25)

    def test_bounds_and_balance(self):
        rng = Random(110)
        for n in (1,2,7,23):
            tau = [2**rng.uniform(-4,4) for _ in range(n)]
            y = [rng.random() for _ in tau]
            for _ in range(100):
                dt = 2**rng.uniform(-5,6)
                l,r = rng.random(),rng.random()
                initial = energy(y,tau)
                lo,hi = min(l,r,*y),max(l,r,*y)
                y,out = remap(y,tau,dt,l,r)
                # Allow rounding in the linear reconstruction, overlap
                # weights, and products on the two sides of the ledger.
                self.assertGreaterEqual(min(out,*y),lo-8*ulp(hi))
                self.assertLessEqual(max(out,*y),hi+8*ulp(hi))
                incoming = dt*(l+r)/2
                err = fsum([initial,incoming,-energy(y,tau),-dt*out])
                self.assertLessEqual(abs(err),8*ulp(initial+incoming))

    def test_abrupt_change(self):
        for initial in (0.,1.):
            for dt in (0.05,0.5,1.3,2.5):
                y = [initial]*20
                for _ in range(100):
                    y,out = remap(y,[1.]*20,dt,1-initial,1-initial)
                    self.assertGreaterEqual(min(out,*y),0)
                    self.assertLessEqual(max(out,*y),1+8*ulp(1.))

    def test_partial_observations(self):
        # A steady inlet of 1 ramps to 5. The signal arrives at t=2.
        rows = [dict(seconds=0.,L162=1.),dict(seconds=4.,L162=5.)]
        ramp = sampled_exit([2.],rows,[0.,1.,2.,3.,4.])
        for measured,expected in zip(ramp,[1.,1.,1.5,2.5],strict=True):
            self.assertAlmostEqual(measured,expected,delta=4*ulp(expected))
        # Observations between accepted times do not reset the reconstruction.
        rows.extend([dict(seconds=5.,L162=2.),dict(seconds=7.,L162=1.)])
        coarse = list(sampled_exit([1.,2.],rows,[0.,4.,7.]))
        dense = list(sampled_exit([1.,2.],rows,list(range(8))))
        self.assertAlmostEqual(coarse[0],fsum(dense[:4])/4)
        self.assertAlmostEqual(coarse[1],fsum(dense[4:])/3)

    def test_clock_validation(self):
        rows = [dict(seconds=t,L162=1.) for t in (0.,1.,2.)]
        for other in (rows[:-1],rows[1:],rows[:2]+rows):
            with self.assertRaises(ValueError):
                list(cadence([C,2*C],dict(reference=rows,other=other)))

    def test_trbdf2_decay_sign(self):
        # One draining cell with a dark inlet. Reconstructing the
        # outgoing value as twice the mean doubles the rate of decay.
        for slope in (False,True):
            limit = (1+sqrt(2))/(2 if slope else 1)
            for factor,positive in ((0.99,True),(1.01,False)):
                y,_ = advance([1.],[1.],limit*factor,0.,0.,slope=slope)
                self.assertEqual(y[0]>0,positive)
