"""Analytic checks for the TR-BDF2 H₂ score partition."""
from math import fsum
import unittest

from check_front_h2 import budget, exchange, partition, reactions, TERMS
from check_front_history import work
from check_h2_turnover import B,GAMMA,C2


def synthetic(x0,xg,x1,m=1.,mg=1.,m1=1.):
    # The tracer carried by advection has the cell abundance. The
    # independent chemical row provides all of the change of fraction.
    def row(a,b,x,y,h,theta):
        mass = theta*b+(1-theta)*a
        inflow = (b-a)/h
        advective = (theta*y+(1-theta)*x)*inflow
        source = (b*y-a*x)/h-advective
        rate = source/mass
        # This synthetic source belongs to the H⁻ channel. Choose a
        # neutral pair in balance to exercise both gross products.
        inventory = .5*(theta*y+(1-theta)*x)
        return dict(previous_fraction=x,fraction=y,previous_mass=a,mass=b,dt=h,
                    eval_mass=mass,inflow=inflow,advection=advective,chemistry=source,
                    mixing=0.,residual=0.,nHtot=1.,nH2=inventory,neutral=-inventory,
                    formation=0.,dissociation=inventory,coefficient=1.,atomic=0.,
                    logK=0.,scaled=inventory,net_neutral=-inventory,
                    hm=rate/2+inventory,ion=0.,electron=0.,hd=0.,lw=0.)
    ms = mg+B*(mg-m)
    xs = (mg*xg+B*(mg*xg-m*x0))/ms
    a = row(m,mg,x0,xg,GAMMA,.5)
    b = row(ms,m1,xs,x1,C2,1.)
    peak = dict(family="x",component=2,k=1,before=x0,mid=xg,after=x1,scale=.05,
                weight=1.,rtol=.0003125,step=1,check=1,accepted=True,value=0.)
    return a,b,peak


class FrontTests(unittest.TestCase):
    def test_pure_coordinate_curvature(self):
        a,b,peak = synthetic(.5,.5+GAMMA*.125,.625)
        parts = partition(peak,*budget(a,b))
        self.assertEqual(parts["stage_term"],0.)
        self.assertLess(parts["log_term"],0.)
        self.assertAlmostEqual(parts["chemical"],0.,places=11)

    def test_mass_flow_at_uniform_abundance(self):
        a,b,peak = synthetic(.25,.25,.25,2.,2.5,3.)
        parts = partition(peak,*budget(a,b))
        self.assertEqual(parts["score"],0.)
        self.assertEqual(parts["advective"],0.)

    def test_moving_mass_and_depletion(self):
        a,b,peak = synthetic(.6,.51,.48,3.,2.75,2.)
        tr,full = budget(a,b)
        self.assertAlmostEqual(tr["chemical"],-.09)
        self.assertAlmostEqual(full["chemical"],-.12)
        self.assertEqual(full["advective"],0.)
        parts = partition(peak,tr,full)
        self.assertGreater(parts["stage_term"],0.)
        self.assertAlmostEqual(parts["stage_term"],fsum(parts[k] for k in TERMS),places=10)
        self.assertAlmostEqual(parts["chemical"],parts["neutral"]+parts["hm"],places=10)

    def test_gross_and_net_have_separate_checks(self):
        a,_,_ = synthetic(.45,.4,.35)
        reactions(a)
        for key in ("formation","chemistry","lw","scaled","net_neutral","logK"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                reactions(dict(a,**{key:a[key]+.01}))

    def test_stationary_detailed_balance(self):
        sample = dict(n=1,i=1,k=2,theta=.5,T=3000.,nH=1.,nHp=1.,nH2=1.,nD=1.,nDp=1.,
                      nHD=1.,nD_tot=3.,hd=0.,coefficient=1.,logK=0.,logK_HD=0.,
                      **{"k"+str(k):1. for k in range(50,56)})
        r = exchange(sample)
        self.assertEqual(r["neutral_over_ion"],1.)
        self.assertEqual(r["stationary_exchange"],0.)
        self.assertEqual(r["paired_exchange"],0.)
        with self.assertRaisesRegex(ValueError,"HD exchange"):
            exchange(dict(sample,k54=2.))

    def test_rejected_work_requires_matching_stages(self):
        solver = dict(mode="trbdf2",step=3,rejected_newton=0,rejected_error=0,dt_s=1,
                      error_estimate=0,gmres=10,newton=4)
        stages = [dict(step=3,stage=label,gmres=5,newton=2) for label in ("midpoint","endpoint")]
        peak = dict(step=3,check=1,dt_s=1,family="x",component=2,k=2,before=.5,mid=.5,
                    after=.5,value=0,rtol=.001,scale=.05,weight=1,limit=1.2,accepted="true")
        midpoint = dict(step=3,check=1,dt_s=1,retry="false")
        self.assertEqual(work(solver,stages,[peak],[midpoint]),(0,10))
        for bad in (dict(gmres=11),dict(rejected_newton=1),dict(newton=5)):
            with self.assertRaises(ValueError):
                work(dict(solver,**bad),stages,[peak],[midpoint])
