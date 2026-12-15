import math
from fractions import Fraction
from pathlib import Path
import struct
import tempfile
import unittest

from check_cloud_ir_window import midpoint_reference
from check_ir_mass import B, face_density, split_storage, terms
from check_ir_propagation import segment, weights


class InfraredTrial(unittest.TestCase):
    def test_stationary_profile(self):
        # A unit incoming beam with absorption and no emission has a
        # known exponential profile. Constant old means lose that shape.
        average=-math.expm1(-2)/2
        for ih in (0.,1.,10.,1000.):
            out,mean=segment(1.,1.,2.,0.,average,ih,True)
            self.assertAlmostEqual(out,math.exp(-2))
            self.assertAlmostEqual(mean,average)
        self.assertNotAlmostEqual(segment(1.,1.,2.,0.,average,10.,False)[1],average)
        # With emission in vacuum the profile is linear.
        self.assertEqual(segment(0.,1.,0.,2.,1.,10.,True),(2.,1.))
        self.assertEqual(weights(0.),(1.,.5))
        self.assertEqual(weights(1e-20),(1.,.5))
        with self.assertRaises(ValueError):
            weights(math.nan)

    def test_dark_absorber(self):
        # For an initially empty absorber the unconstrained reconstruction
        # emits a negative exit intensity. The only nonnegative profile with
        # zero mean is zero. Backward Euler then has an exact exponential.
        free=math.exp(-10)-10*weights(10.)[0]*weights(20.)[0]
        self.assertLess(free,0.)
        out,mean=segment(1.,1.,10.,0.,0.,10.,True)
        self.assertAlmostEqual(out,math.exp(-20))
        self.assertAlmostEqual(mean,weights(20.)[0])
        with self.assertRaises(ValueError):
            segment(1.,1.,10.,0.,-.1,10.,True)

    def test_integrated_transport(self):
        for chi,emit in [(0.,0.),(0.,1.),(.5,1.),(12.,0.)]:
            for previous in (0.,.01,.5,2.):
                for balanced in (False,True):
                    L,ih,I=.75,3.,1.
                    out,mean=segment(I,L,chi,emit,previous,ih,balanced)
                    self.assertGreaterEqual(min(out,mean),0.)
                    self.assertAlmostEqual(out-I,L*(emit-chi*mean+ih*(previous-mean)))

    def test_inverse_history_includes_negative_excess(self):
        # In units of bath energy the first endpoint is positive even
        # though the linear BDF history would have negative intensity.
        old=[[3.0],[1.0],[0.0],[0.0]]
        target=[-.875,1.5]
        fictitious=[float(x+float(B)*(x-y[0])) for x,y in zip(target,old[:2])]
        self.assertLess(fictitious[0],-1)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"old-2.bin"
            p.write_bytes(struct.pack("=4d",*fictitious,0.,0.))
            ans=midpoint_reference(old,p.parent,2)
            for x,y in zip(ans[:2],target):
                self.assertLessEqual(abs(x[0]-y),2*math.ulp(y))
            p.write_bytes(p.read_bytes()[:-1])
            with self.assertRaises(struct.error):
                midpoint_reference(old,p.parent,2)

    def test_fixed_flux_roundoff(self):
        # An increment smaller than half an ulp leaves rho unchanged
        # in each stage, yet survives in the continuity residual.
        flux=2.**-54
        a=dict(dt=1.,V=1.,rho=1.,inner=0.,outer=-flux,mass=-flux,thermal=0.)
        row=terms(1.,a,a)
        self.assertEqual(row["gap"],-(2+B)*Fraction(flux))
        self.assertEqual(row["nearest"],row["gap"])
        self.assertEqual(row["row"],row["gap"])
        stored=Fraction(1)
        for i in range(8):
            stored=split_storage(stored,a,a)
        # The exact increment per step is smaller than one density spacing.
        self.assertLessEqual(abs(stored-1-8*row["expected"]),8*math.ulp(float(stored-1)))
        self.assertEqual(row["other_tr"]+row["other_end"],0)
        # A representable correction that was not taken is distinguishable.
        row=terms(1.,a,dict(a,outer=-4*flux,mass=-4*flux))
        self.assertEqual(row["other_end"],1)
        self.assertEqual(row["gap"]-row["nearest"],-4*flux)

    def test_upwind_density(self):
        r=[0.,1.,3.,6.]
        centre=[.5,2.,4.5]
        for v in (-1.,1.):
            for j in (1,2):
                result=face_density(centre,centre,r,v,j)
                self.assertEqual(result, r[j] if (v<0)==(j==1) else centre[0 if v>0 else 2])
        self.assertEqual(face_density([1.,4.,2.],centre,r,-1.,1),4.)


if __name__=="__main__":
    unittest.main()
