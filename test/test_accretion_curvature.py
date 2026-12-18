"""Simple limits of the timestep and molecular diagnostics."""
from math import log1p
import unittest

from check_accretion_curvature import diagnostic, normalized, sample


class Curvature(unittest.TestCase):
    def test_common_weights(self):
        a = dict(family="E",after=4.,weight=.5,scale=2.,rtol=.25)
        b = dict(a,after=5.)
        self.assertEqual(normalized(a,b),2*log1p(1/6))
        self.assertEqual(normalized(a,b,dict(a,scale=1.,weight=1.)),4*log1p(.2))
        self.assertEqual(normalized(dict(a,family="u"),b),1.)

    def test_neutral_pair(self):
        q = dict(nH=1.,nH2=1.,nH_tot=4.,x=.5,available=1.,lnK=0.,collider=2.,
                 root=.5,hm=0.,ion=0.,net=0.,electron=0.,lw=0.,hd=0.,total=0.)
        self.assertEqual(sample(q)["neutral_s"],.1)
        self.assertEqual(sample(q)["departure"],0.)
        for field in ("nH2","net","total"):
            with self.assertRaises(ValueError):
                sample(dict(q,**{field:2.}))

    def test_midpoint_is_not_the_tr_endpoint(self):
        base = dict(step=1,dt=2.,k=2)
        r = dict(base,scale=.05,rtol=.01,weight=1.,before=.25,mid=.5,after=.25)
        rows = [dict(base,label=name,x=x,root=.25,departure=x-.25,dx_s=0.,neutral_s=.1)
                for name,x in zip(("before","material","tr","after"),(.25,.375,.5,.25))]
        result = diagnostic(r,rows)
        self.assertEqual(result["stationary"],0.)
        self.assertLess(result["score"],0.)
        self.assertEqual(result["shift"],result["score"])
        rows[1],rows[2] = rows[2],rows[1]
        with self.assertRaises(ValueError):
            diagnostic(r,rows)


if __name__=="__main__":
    unittest.main()
