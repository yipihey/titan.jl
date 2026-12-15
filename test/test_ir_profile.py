import math
import unittest
from decimal import localcontext

from check_ir_propagation import wave
from check_ir_escape import exact
from cloud_ir_chords import chords, integrate, power_limits
from cloud_ir_profile import response, sources, weights


class TestProfiles(unittest.TestCase):
    def test_variable_segments(self):
        # Transparent old profile R(s)=2-s on [0,1]. The instantaneous
        # rate is 1. First recover it from the prescribed boundary,
        # then from the unequal pair of adjacent segment means.
        upstream=(2.,0.)
        for start,L in ((0.,.25),(.25,.75)):
            left=2-start
            M=left-L/2
            ih=2.
            src,upstream=response(L,0.,0.,ih,M,upstream,"fit")
            self.assertAlmostEqual(src.minimum,ih*(left-L))
            self.assertAlmostEqual(src.maximum,ih*left)
            # At s=L integrate ih*exp(-ih*(L-s))*(left-s).
            expected=(left+1/ih)*(-math.expm1(-ih*L))-L
            self.assertAlmostEqual(src.exit,expected)
            self.assertAlmostEqual(src.mean,M-expected/(ih*L))

    def test_stationary_beam(self):
        for kind in ("shape","fit"):
            for x in (0.,1e-18,1e-6,.25,1.,10.,400.):
                for y in (.01,1.,10.):
                    w,v=weights(x)
                    M=w+.25*v
                    src,_=response(1.,x,.25,y,M,(1.,0.),kind)
                    self.assertAlmostEqual(math.exp(-x-y)+src.exit,math.exp(-x)+.25*w)
                    self.assertAlmostEqual(weights(x+y)[0]+src.mean,M)

    def test_dark_and_signed_histories(self):
        for kind in ("shape","fit"):
            for m in (0.,.01,-.01):
                src,_=response(1.,0.,1.,2.,m,(0.,0.),kind)
                self.assertAlmostEqual(src.exit+2*src.mean,1+2*m)
                if m>=0:
                    self.assertGreaterEqual(src.minimum,1.)
                else:
                    self.assertLess(src.minimum,1.)
        # A large upstream illumination cannot produce a negative
        # old exit in the reconstructed downstream profile.
        src,_=response(1.,0.,0.,1.,.25,(10.,0.),"fit")
        self.assertEqual(src.binding,"exit")
        self.assertEqual(src.minimum,0.)
        self.assertEqual(src.maximum,.5)
        # Shell 83. Direct subtraction at the zero-exit bound can
        # make the total stage source spuriously negative here.
        q=2.5578321624692484e-34
        src,_=response(7.554021801208852e17,3.7408361257067235e-27,q,
                       4.675622932358752e-16,.005057638009312864,(.05,0.),"fit")
        self.assertEqual(src.binding,"exit")
        self.assertEqual(src.minimum,q)

    def test_uniform_bath(self):
        data=[dict(r=r,V=4*math.pi/3*(r**3-(r-1)**3),bath=1.,h=2.,chi=.1,
                   emit=0.,lab_c=0.) for r in (1.,2.,3.)]
        old=[0.]*12
        for kind in ("shape","fit"):
            profile=sources(data,old,chords,kind)
            for zone in (2,3):
                pin,pout,mean,previous=integrate(data,old,zone,0,profile=profile)
                self.assertAlmostEqual(pin,0.)
                self.assertAlmostEqual(pout,0.)
                self.assertAlmostEqual(mean,1.)
                self.assertEqual(previous,0.)
                ref=power_limits(data,old,zone,outer_area=True)
                result=power_limits(data,old,zone,outer_area=True,profile=profile)
                for key in ref:
                    self.assertAlmostEqual(ref[key],result[key])

    def test_wave_refinement(self):
        errors=[wave(k,k,kind="fit")["relative_l1"] for k in (16,32,64)]
        self.assertTrue(errors[0]>errors[1]>errors[2])
        self.assertLess(errors[2],wave(64,64)["relative_l1"])

    def test_surface_light_cone(self):
        # The final segment has length 2/3 for a single annulus
        # spanning a sphere of unit radius. Set c dt to 1/3.
        dt=(1/3)/2.99792458e10
        data=[dict(r=1.,bath=1.,chi=0.,emit=3.)]
        with localcontext() as ctx:
            ctx.prec=70
            # A steady, continuous linear history rises from 0 to
            # 4 along the two halves. The outgoing means are 1 and 3.
            for kind in ("fit","shape"):
                row,=exact(data,[1.,3.],dt,kind)
                self.assertAlmostEqual(row["fraction"],.5)
                self.assertAlmostEqual(row["edge"],4.)
                self.assertAlmostEqual(row["average"],4.)
            uniform,=exact(data,[1.,3.],dt,"constant")
            self.assertAlmostEqual(uniform["average"],3.5)
            # Once the upstream face enters the light cone the
            # one-segment expression is invalid.
            with self.assertRaises(AssertionError):
                list(exact(data,[1.,3.],3*dt,"constant"))


if __name__=="__main__":
    unittest.main()
