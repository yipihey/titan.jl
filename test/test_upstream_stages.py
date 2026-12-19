"""Check molecular quadrature independently of a cloud checkpoint."""
import unittest
from math import fsum

from check_front_h2 import budget
from check_upstream_stages import binding_split, derivative, partition, thermal_split
from cloud_centre import L_SUN
from test_front_h2 import synthetic, GAMMA


def example(x0,xg,x1,*,masses=(1.,1.,1.),left=0.,error=0.):
    a,b,_=synthetic(x0,xg,x1,*masses)
    a["theta"],b["theta"]=.5,1.
    _,full=budget(a,b)
    def sample(x,power):
        return dict(xH2=x,h2_scale_erg=L_SUN,h2_binding=power,face_density_h2_adv=0.)
    first=dict(**sample(x0,left+error),native=left)
    last=dict(**sample(x1,derivative(b)),dt_s=1.,dx_saved=x1-x0)
    from check_upstream_work import drift
    last["dx_trapezoid"]=(drift(first)+drift(last))/2
    return a,b,full,first,last


class StageTests(unittest.TestCase):
    def test_binding_at_an_abundance_maximum(self):
        # In the middle cell the original energy is linear, while both
        # the abundance and the shifted energy have zero limited slope.
        face=binding_split([0.,1.,2.,3.],[1.,2.,3.],[.25,.5,.25],4.)
        self.assertEqual(face(1,-1.),(1.5,.5,.5))
        self.assertEqual(face(2,1.),(2.5,.5,-.5))

    def test_constant_abundance_on_nonuniform_grid(self):
        face=binding_split([0.,1.,3.,8.],[10.,2.,1.],[.75]*3,4.)
        for i,v in ((1,-1.),(2,1.)):
            self.assertAlmostEqual(face(i,v)[2],0.)

    def test_temperature_and_composition(self):
        # e=T*x with T falling from 3 to 2 and x increasing from 2 to 5.
        r=dict(mass=2.,T=2.,E0=6.,e=10.)
        eos=dict(step=17,k=2,T0=3.,T1=2.,e00=6.,e10=4.,e01=15.,e11=10.)
        self.assertEqual(thermal_split(eos,r,17,2,3.),
                         dict(temperature=-7.,other_eos=15.,order_spread=6.))
        with self.assertRaisesRegex(ValueError,"EOS endpoints"):
            thermal_split(eos,r,18,2,3.)

    def test_bulk_transport(self):
        args=example(.5,.5,.5,masses=(1.,1.5,2.))
        for stage in args[:2]:
            self.assertEqual(derivative(stage),0.)
        self.assertEqual(fsum(partition(*args).values()),0.)

    def test_constant_rate(self):
        parts=partition(*example(.25,.25+.125*GAMMA,.375,left=.125,error=.0625))
        self.assertAlmostEqual(parts["endpoint"],.15625)
        self.assertAlmostEqual(parts["precision"],-.03125)
        self.assertAlmostEqual(parts["sampling"],0.)
        self.assertAlmostEqual(parts["weighting"],0.)

    def test_unequal_weights(self):
        args=example(.25,.5,.375,masses=(1.,2.,2.5))
        parts=partition(*args)
        self.assertNotEqual(parts["weighting"],0.)
        self.assertAlmostEqual(fsum(parts.values()),.125)
        self.assertAlmostEqual(parts["sampling"]+parts["weighting"],.125-parts["endpoint"])

    def test_solver_defect(self):
        a,b,_,first,last=example(.25,.5,.375)
        a["residual"]=a["chemistry"]
        a["hm"]-=a["chemistry"]/2
        a["chemistry"]=0.
        _,full=budget(a,b)
        parts=partition(a,b,full,first,last)
        self.assertTrue(parts["solver"]>0)
        self.assertAlmostEqual(fsum(parts.values()),.125)

    def test_wrong_snapshot(self):
        args=example(.25,.5,.375)
        args[-1]["dx_trapezoid"]+=1
        with self.assertRaisesRegex(ValueError,"quadrature"):
            partition(*args)


if __name__=="__main__":
    unittest.main()
