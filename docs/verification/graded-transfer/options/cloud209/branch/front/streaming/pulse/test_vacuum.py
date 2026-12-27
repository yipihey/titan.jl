import unittest
from math import exp, fsum

from vacuum import advance, benchmark, C


class VacuumTest(unittest.TestCase):
    def test_geometry_and_variance(self):
        rows = list(benchmark([C,2*C]))
        self.assertAlmostEqual(rows[0]["centroid_s"],7/12)
        for row in rows[1::2]:
            self.assertAlmostEqual(row["centroid_s"],1)
            self.assertAlmostEqual(row["spread_s"]**2,1/row["split"])

    def test_steady(self):
        for slope in (False,True):
            y,out = advance([1.,1.],[1.,3.],7.,1.,1.,slope=slope)
            self.assertAlmostEqual(out,1)
            self.assertAlmostEqual(fsum(y),2)

    def test_single_shell_relaxation(self):
        def error(n):
            y = [0.]
            for i in range(n):
                y,out = advance(y,[1.],1/n,1.,1.)
            return abs(out-(1-exp(-1)))
        self.assertAlmostEqual(error(64)/error(128),4,delta=0.03)

    def test_linear_ramp(self):
        # Unit temporal slope and unit propagation speed. The exact
        # shell averages are delayed by the midpoint distances.
        y,out = advance([9.5,7.5,5.],[1.,3.,2.],0.5,10.,10.5,slope=True)
        for v,w in zip(y,[10.,8.,5.5]):
            self.assertAlmostEqual(v,w)
        self.assertAlmostEqual(out,4.5)

    def test_unlimited_reconstruction_can_be_negative(self):
        _,out = advance([0.],[1.],0.01,1.,1.,slope=True)
        self.assertLess(out,0)


if __name__=="__main__":
    unittest.main()
