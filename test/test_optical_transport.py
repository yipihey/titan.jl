"""Independent solutions for prescribed spherical optical transport."""
import unittest
from math import exp, fsum, sqrt

from optical_transport import C, Linear, Shell, implicit, retarded


class TransportTest(unittest.TestCase):
    times = [0.,1.,2.,4.,5.,8.]

    def series(self,f):
        return Linear(self.times,[f(t) for t in self.times])

    def constant(self,value):
        return self.series(lambda t:value)

    def test_pulse(self):
        boundary = Linear(self.times,[0.,0.,1.,1.,0.,0.])
        cells = [Shell(a,b,self.constant(v),self.constant(0.),0.)
                 for a,b,v in [(1.,3.,1.),(3.,5.,2.)]]
        self.assertRaises(ValueError,retarded,boundary,cells,2.99)
        for t in (3.,3.75,4.,4.25,5.,6.,7.5,8.):
            origin,power,energy = retarded(boundary,cells,t)
            self.assertEqual(origin,t-3.)
            self.assertEqual(power,boundary(t-3.))
            self.assertAlmostEqual(energy,boundary.integral(t-3.))
        self.assertEqual(energy,3.)

    def test_linear_source(self):
        # At constant speed the delay from a randomly selected volume
        # element has mean (outer radius - volume-weighted radius)/v.
        a,b,v = 1.,3.,2.
        radius = 3*(b**4-a**4)/(4*(b**3-a**3))
        source = self.series(lambda t:2.+3*t)
        first = Shell(a,b,self.constant(v),source,0.)
        second = Shell(b,4.,self.constant(1.),self.constant(-1.),0.)
        energies = []
        for t in (3.,7.):
            _,power,energy = retarded(self.constant(4.),[first,second],t)
            self.assertAlmostEqual(power,4.+source(t-1.-(b-radius)/v)-1.,places=12)
            energies.append(energy)
        self.assertAlmostEqual(energies[1]-energies[0],
                               4*(3.+source(5.-1.-(b-radius)/v)),places=12)

    def test_time_dependent_speed(self):
        speed = self.series(lambda t:1.+t)
        cells = [Shell(i,i+1,speed,self.constant(0.),0.) for i in range(1,4)]
        for t in (2.,3.25,6.,8.):
            origin,power,energy = retarded(self.constant(5.),cells,t)
            start = sqrt((1+t)**2-6)-1
            self.assertAlmostEqual(origin,start,places=13)
            self.assertAlmostEqual(power,5*(1+t)/(1+start),places=12)
            self.assertAlmostEqual(energy,5*start,places=12)

    def test_energy_derivative(self):
        # Within a smooth interval, compare the independent power and
        # cumulative energy formulas by composite Simpson integration.
        speed = self.series(lambda t:9.-t)
        cells = [Shell(i,i+1,speed,self.series(lambda t:i*t+1),0.) for i in (1,2)]
        n = 64
        samples = [retarded(self.series(lambda t:1.+t),cells,6.+i/n) for i in range(n+1)]
        integral = fsum((1 if i in (0,n) else 4 if i%2 else 2)*s[1]
                        for i,s in enumerate(samples))/(3*n)
        self.assertAlmostEqual(integral,samples[-1][2]-samples[0][2],places=8)

    def test_donor(self):
        # V/(A v) = 7/12 for [1,2] at unit speed.
        tau = 7/12
        cell = Shell(1.,2.,self.constant(1.),self.constant(2.),3*tau)
        for power, in implicit(self.constant(1.),[cell],parts=2):
            self.assertAlmostEqual(power,3.,places=13)
        cell = Shell(1.,2.,self.constant(1.),self.constant(0.),0.)
        errors = []
        for parts in (16,32,64):
            rise = list(implicit(self.constant(1.),[cell],parts=parts))
            errors.append(abs(rise[1][0]-(1-exp(-1/tau))))
        for a,b in zip(errors,errors[1:]):
            self.assertAlmostEqual(a/b,4.,delta=.1)

    def test_invalid(self):
        zero = self.constant(0.)
        for v in (0.,-1.,2*C):
            self.assertRaises(ValueError,Shell,1.,2.,self.constant(v),zero,0.)
        cell = Shell(1.,2.,self.constant(C),zero,0.)
        self.assertRaises(ValueError,retarded,zero,[cell,cell],3.)
        self.assertRaises(ValueError,list,implicit(zero,[cell,cell]))
        self.assertRaises(ValueError,Linear,[1.,1.],[0.,1.])


if __name__=="__main__":
    unittest.main()
