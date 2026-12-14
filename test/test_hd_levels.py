import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_hd_levels import downward, populations, solve
from cloud_hd_spectrum import K, lipovka, lte


class RotationalBalance(unittest.TestCase):
    # A synthetic three-level system avoids an external data dependency.
    lines = [(120.,3,120.,5e-8),(360.,5,240.,4e-7)]
    rates = {(1,0):2e-11,(2,0):5e-13,(2,1):3e-11}

    def test_two_levels(self):
        T,n,bath = 200.,1e4,54.5
        p,loss,kinetic = solve(self.lines[:1],self.rates,T,n,bath)
        x = 1/math.expm1(120/bath)
        ratio = 3*(5e-8*x + n*2e-11*math.exp(-120/T))/(5e-8*(1+x)+n*2e-11)
        self.assertAlmostEqual(p[1],ratio/(1+ratio),places=15)
        self.assertGreater(loss,0)
        self.assertAlmostEqual(kinetic/loss,1.,places=14)

    def test_stationary_fluxes(self):
        # Non-reversible cycle, rates from i to j. Test every balance row.
        r = [[0,3,1],[4,0,1],[2,9,0]]
        p = populations(r)
        self.assertAlmostEqual(sum(p),1.)
        for i in range(3):
            self.assertAlmostEqual(sum(x*row[i] for row,x in zip(r,p)),sum(r[i])*p[i],places=14)
        with self.assertRaises(ValueError):
            populations([[0.,0.],[0.,0.]])

    def test_radiative_and_collisional_balance(self):
        T = 180.
        weights = [1.,3*math.exp(-120/T),5*math.exp(-360/T)]
        Z, vacuum = lte(self.lines,T,0)
        self.assertAlmostEqual(sum(weights),Z)
        self.assertLess(abs(lte(self.lines,T,T)[1]),1e-14*vacuum)
        for n in (0.,1e4,1e6):
            p,loss,kinetic = solve(self.lines,self.rates,T,n,T)
            for i,w in enumerate(weights):
                self.assertAlmostEqual(p[i],w/Z,places=14)
            self.assertLess(abs(loss),1e-14*vacuum)
            self.assertLess(abs(kinetic),1e-12*vacuum)
        self.assertLess(solve(self.lines,self.rates,T,1e4,220.)[1],0)

    def test_dilute_and_dense_limits(self):
        T = 120.
        low = sum(K*E*g*math.exp(-E/T)*self.rates[j,0]
                  for j,(E,g,_,_) in enumerate(self.lines,1))
        # Densities lie >12 orders on either side of A/k.
        for n in (1e-10,1e18):
            expected = low*n if n<1 else lte(self.lines,T,0.)[1]
            self.assertAlmostEqual(solve(self.lines,self.rates,T,n,0.)[1]/expected,1.,places=12)

    def test_interpolation_and_reference_domain(self):
        table = {100.:{(1,0):1.},120.:{(1,0):2.}}
        for T in table:
            self.assertEqual(downward(table,T),table[T])
        self.assertEqual(downward(table,110.)[1,0],1.5)
        with self.assertRaises(ValueError):
            downward(table,99.)
        self.assertIsNone(lipovka(99.,1e3))
        self.assertIsNone(lipovka(100.,1.01e8))
        self.assertAlmostEqual(math.log10(lipovka(100.,1e6)),-20.79569312,places=12)
        self.assertAlmostEqual(math.log10(lipovka(1000.,1.)),-23.15998,places=12)
