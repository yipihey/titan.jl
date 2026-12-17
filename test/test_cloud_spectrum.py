import math
import unittest

from check_cloud_surface import selection, surface_criteria
from cloud_spectrum import contributions, crossings, interpolate, pair


class TestSpectrum(unittest.TestCase):
    def test_interpolation(self):
        xs = [-3.,-1.,1.5]
        self.assertAlmostEqual(interpolate(xs,[x*x+2*x-4 for x in xs]),-4.)
        self.assertEqual(interpolate([-2.,3.],[-5.,5.]),-1.)
        for args in ([1.,2.],[-1.,-1.,2.],[-2.,1.,.5],[-1.,math.inf]):
            with self.assertRaises(ValueError):
                interpolate(args,args)

    def test_low_words(self):
        def event(delay):
            rows = [dict(step=i,logn=i-1.5,T_K=20+i,xH2=.5,xHp=0.,logQ=3.,
                         first_face_cm_s=-5.,time_s=2.**54,time_lo_s=(i+1)/10+delay)
                    for i in range(4)]
            return "logn",0.,rows
        for shift in (.15,-.15):
            bounds,results = pair(event(0),event(shift))
            self.assertAlmostEqual(bounds["delay_min_s"],shift-.1)
            self.assertAlmostEqual(bounds["delay_max_s"],shift+.1)
            for row,base,other in results:
                self.assertAlmostEqual(row["delay_s"],shift)
                self.assertEqual(base["T_K"],other["T_K"])
        a = event(0.)
        a[2][2]["logn"] = -.1
        with self.assertRaises(ValueError):
            pair(a,event(0.))

    def test_first_descent(self):
        cfg = {"microphysics":{"x_primordial":.75}}
        rows = [dict(logn_c=x,has_protostar=0) for x in (11,12,12.2,13,14,15)]
        def events(xs):
            return list(crossings(rows,xs,cfg,12))
        xs = [.1,.4,.7,.45,.23,.21]
        self.assertEqual([r[:2] for r in events(xs)],
                         [("density_12",2),("xH2_0.5",3),("xH2_0.25",4)])
        for i in (3,4):
            with self.assertRaises(ValueError):
                events(xs[:i]+[.5 if i==3 else .25]+xs[i+1:])
        with self.assertRaises(ValueError):
            list(crossings(rows,xs,cfg,15))

    def test_partition_decomposition(self):
        a,b = dict(T_K=3000.,logQ=50.),dict(T_K=4000.,logQ=51.)
        models = ([(0.,1)],[(0.,2)])
        ab = contributions(a,b,models)
        ba = contributions(b,a,models[::-1])
        keys = ("levels_dlnK","temperature_dlnK","residual_dlnQ_over_K")
        for key in keys:
            self.assertAlmostEqual(ab[key],-ba[key])
        self.assertAlmostEqual(ab[keys[0]],-math.log(2.))
        self.assertAlmostEqual(sum(ab[k] for k in keys),1.)

    def test_surface_gates(self):
        def evaluate(rho,x,u):
            def face(i):
                return dict(rho=rho,xH2=x,u_cm_s=u if i>=3 else 0.,cs_inner=1.,cs_outer=1.)
            limits = surface_criteria(face,6)
            self.assertEqual(selection(face,6),(limits["edge"],limits["shock"]))
            return selection(face,6)
        self.assertEqual(evaluate(1e-4,.25,-2.),(0,0))
        self.assertEqual(evaluate(1e-4,.24,0.),(0,0))
        self.assertEqual(evaluate(1e-4,.24,-2.),(2,3))
        self.assertEqual(evaluate(.01,.24,0.),(5,0))
