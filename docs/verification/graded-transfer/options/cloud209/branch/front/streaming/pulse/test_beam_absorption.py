from math import exp, expm1, fsum
import unittest

from beam_absorption import depth, trace


class BeamTests(unittest.TestCase):
    def test_piecewise_depth(self):
        self.assertAlmostEqual(depth([0,1,3,6],[0,2,0,6],.5,4),3.75)

    def test_steady_beam(self):
        # Pre-fill with zero, then illuminate for longer than a crossing.
        for k in (0.,1e-12,.4,3.):
            loss,stored,escape = trace([0.,1.],[0.],[0.,4.],[1.,1.],[[k,k]],sub=16)
            self.assertAlmostEqual(escape,3*exp(-k),places=12)
            self.assertAlmostEqual(stored[0],-expm1(-k)/k if k else 1.,places=10)
            self.assertAlmostEqual(loss[0]+stored[0]+escape,4.,places=13)
            if k==1e-12:
                self.assertAlmostEqual(loss[0]/k,3.5,places=10)

    def test_nonuniform_grid(self):
        args = ([0.,.5,2.],[1.,3.],[0.,.1,1.],[0.,1.,2.],[[.3,.1,1.],[0.,.2,.1]])
        loss,stored,out = trace(*args)
        self.assertAlmostEqual(fsum(loss+stored+[out]),5.4)
        self.assertGreater(min(*loss,*stored,out),0.)
        with self.assertRaises(ValueError):
            trace(*args,sub=0)

    def test_dark_inlet(self):
        loss,stored,out = trace([0.,2.],[6.],[0.,.5],[0.,0.],[[0.,0.]])
        self.assertEqual(loss,[0.])
        self.assertAlmostEqual(stored[0],4.5)
        self.assertAlmostEqual(out,1.5)


class ShellResponse(unittest.TestCase):
    def test_implicit_absorption(self):
        from retarded import RadialHistory
        # Spatially uniform sink in a unit sphere, ramping linearly in time.
        # Integrating 3x² (1-x²)/2 gives 1/5 for the stored response.
        h = RadialHistory([0.,1.],[0.],[1.,0.])
        stored,out = h.advance(1.,[1.,0.],absorption=[.5])
        self.assertAlmostEqual(stored[0],1/1.1)
        self.assertAlmostEqual(out+stored[0]+.25*stored[0],1.)

    def test_failed_step_leaves_history_unchanged(self):
        from retarded import RadialHistory
        h = RadialHistory([0.,1.],[0.],[0.,0.])
        with self.assertRaises(ValueError):
            h.advance(1.,[0.,-1.],absorption=[1.])
        self.assertEqual(h.records,[])
        self.assertEqual(h.t,0.)

    def test_response_is_causal(self):
        from retarded import RadialHistory
        results = []
        for k in (0.,.1):
            h = RadialHistory([0.,1.,3.],[1.,2.],[1.,0.,0.])
            stored,faces = h.advance(2.,[1.,0.,0.],faces=True,absorption=[.1,k])
            results.append((stored[0],faces[1]))
        self.assertEqual(*results)

    def test_geometry_units(self):
        from absorption_check import residence
        # Radii in light seconds. Constant unit power persists for a shell
        # initialized with the appropriate steady stored energy.
        for mean,tau in ((True,1.),(False,7/12)):
            loss, = residence([1.,2.],[tau],[0.,3.],[1.,1.],[[.1,.1]],mean)
            self.assertAlmostEqual(loss,.3*tau)
