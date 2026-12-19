"""Analytic checks for absorption, source geometry and time remapping."""
from math import exp, expm1
import unittest

from optical_packets import Layer, budgets, composite, transmitted
from optical_transport import Linear, retarded


class PacketTest(unittest.TestCase):
    def series(self,f):
        t = [0.,1.,2.,3.,4.,5.,6.,7.,8.]
        return Linear(t,[f(x) for x in t])

    def constant(self,value):
        return self.series(lambda t:value)

    def test_absorbing_slab(self):
        for rate in (1.e-20,.125):
            cell = Layer(1.,3.,self.constant(2.),self.constant(0.),0.,
                         self.constant(rate),self.constant(5.))
            light = self.constant(3.)
            row, = budgets(light,[cell],3.,6.)
            absorbed = -9*expm1(-rate)
            self.assertAlmostEqual(row["absorbed"]/absorbed,1.,places=12)
            self.assertAlmostEqual(row["initial"],absorbed/(3*rate),places=12)
            self.assertAlmostEqual(row["initial"],row["final"],places=12)
            self.assertAlmostEqual(row["outgoing"],9*exp(-rate),places=12)
            self.assertAlmostEqual(row["weighted"],45*exp(-rate),places=11)
            self.assertAlmostEqual(row["residual"],0.,places=12)

    def test_uniform_source(self):
        # v = 1, absorption = 1. A steady source emits r² dr per
        # second. Exit power is the integral of r² exp(r-2) on [1,2].
        cell = Layer(1.,2.,self.constant(1.),self.constant(7/3),0.,
                     self.constant(1.),self.constant(0.))
        light = self.constant(0.)
        output = 2-exp(-1)
        row, = budgets(light,[cell],3.,6.)
        self.assertAlmostEqual(row["outgoing"]/3,output,places=7)
        self.assertAlmostEqual(row["absorbed"]/3,7/3-output,places=7)
        self.assertAlmostEqual(row["initial"],7/3-output,places=7)

    def test_piecewise_speed(self):
        # The two speeds have different slopes and knots. Compare to
        # the independent cumulative solution for no absorption.
        light = self.series(lambda t:2.+abs(t-4.5))
        cells = [Layer(i,i+1,self.series(lambda t:1.+abs(t-i-3)/2),
                       self.series(lambda t:.1*t*i),0.,self.constant(0.),
                       self.constant(1.)) for i in (1,2)]
        coarse = list(budgets(light,cells,3.,7.))
        fine = list(budgets(light,cells,3.,7.,composite(4)))
        for j,row in enumerate(fine,1):
            start = retarded(light,cells[:j],3.)[2]
            _,p,stop = retarded(light,cells[:j],7.)
            self.assertAlmostEqual(row["outgoing"],stop-start,places=9)
            self.assertAlmostEqual(row["residual"],0.,places=9)
            self.assertLess(abs(row["residual"]),abs(coarse[j-1]["residual"]))
            self.assertAlmostEqual(transmitted(light,cells[:j],7.),p,places=12)
        self.assertRaises(ValueError,list,budgets(light,cells,0.,7.))
        self.assertRaises(ValueError,list,budgets(light,cells,3.5,7.))

    def test_time_varying_removal(self):
        light = self.constant(1.)
        cell = Layer(1.,3.,light,self.constant(0.),0.,
                     self.series(lambda t:t/4),self.constant(0.))
        self.assertAlmostEqual(transmitted(light,[cell],4.),exp(-(4**2-2**2)/8),places=13)
        row, = budgets(light,[cell],3.,6.)
        self.assertAlmostEqual(row["outgoing"],2*(exp(-1)-exp(-2.5)),places=9)
        self.assertAlmostEqual(row["residual"],0.,places=8)

    def test_geometric_storage_and_impulse(self):
        # In steady free streaming U = L Δr/v, irrespective of radius.
        # Integrate a time-dependent momentum opacity independently.
        light = self.constant(3.)
        cell = Layer(1.,2.,self.constant(2.),self.constant(0.),0.,
                     self.constant(0.),self.series(lambda t:1.+t))
        row, = budgets(light,[cell],3.,6.)
        self.assertAlmostEqual(row["initial"],1.5,places=13)
        self.assertAlmostEqual(row["weighted"],3*(3+(36-9)/2),places=12)
        self.assertAlmostEqual(row["absorbed"],0.,places=15)


if __name__=="__main__":
    unittest.main()
