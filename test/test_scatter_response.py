"""Independent tests for a local change of transport divergence."""
from decimal import Decimal, localcontext
import math
import unittest

from check_scatter_adaptive import local_response


class Response(unittest.TestCase):
    def test_constant_opacity(self):
        # Direct high precision integration of (start - F/tau) exp(-tau*t)
        # + F/tau gives an independent reference even close to tau=0.
        for tau in (0.,1e-16,1e-9,0.9,1.,8.,100.,1e5):
            for old,source in ((0.,1.),(2.,0.),(1.,-3.),(-1.,2.)):
                with self.subTest(tau=tau,old=old,source=source), localcontext() as ctx:
                    ctx.prec=90
                    t,x,f=map(Decimal,(tau,old,source))
                    if t:
                        e=(-t).exp()
                        endpoint=(x-f/t)*e+f/t
                        mean=(x-f/t)*(1-e)/t+f/t
                    else:
                        endpoint,mean=x+f,x+f/2
                    last,avg=local_response(tau,old,source)
                    budget=16*math.ulp(abs(old)+abs(source))
                    self.assertAlmostEqual(last,float(endpoint),delta=budget)
                    self.assertAlmostEqual(avg,float(mean),delta=budget)
                    self.assertAlmostEqual(last-old+tau*avg,source,delta=budget)
                    # Integrating two half intervals with unchanged material
                    # must agree on both the endpoint and interval exposure.
                    mid,a=local_response(tau/2,old,source/2)
                    end,b=local_response(tau/2,mid,source/2)
                    self.assertAlmostEqual(end,last,delta=budget)
                    self.assertAlmostEqual((a+b)/2,avg,delta=budget)

    def test_internal_face(self):
        # One face redistributes energy between two unequal volumes.
        # Energy left in the radiation plus gas absorption must sum to zero.
        escaped=0.
        for volume,tau,energy in ((2.,0.125,-3.),(19.,1000.,3.)):
            last,avg=local_response(tau,0.,energy/volume)
            escaped+=volume*(last+tau*avg)
        self.assertAlmostEqual(escaped,0.,delta=16*math.ulp(3.))
        with self.assertRaises(ValueError):
            local_response(-0.1,0.,1.)


if __name__=="__main__":
    unittest.main()
