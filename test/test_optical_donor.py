"""Independent analytic limits for the isolated optical pulse test."""
from decimal import Decimal, localcontext
from itertools import groupby
from math import exp, prod, ulp
from pathlib import Path
import sys
import unittest

from check_optical_donor import C, escaped, pulse, records, transit


def partial_fractions(intervals,t):
    """Invert the product of Laplace transforms for distinct holding times."""
    with localcontext() as ctx:
        ctx.prec = 60
        means = list(map(Decimal,intervals))
        if len(set(means))!=len(means):
            raise ValueError("Repeated poles")
        survival = sum((-Decimal(t)/a).exp()*prod(a/(a-b) for b in means if a!=b)
                       for a in means)
        return float(1-survival)


def archived(directory):
    groups = groupby(records(directory/"faces.csv"),lambda row:int(row["step"]))
    table = (r for r in records(directory/"transit.csv") if r["parts"]=="1")
    errors = []
    for (step,group),row in zip(groups,table,strict=True):
        sample = list(group)
        if step!=int(row["step"]) or [int(r["k"]) for r in sample]!=list(range(46,66)):
            raise ValueError("Mismatched pulse interval")
        r = [float(a["r"]) for a in sample]
        h = [float(a["h"]) for a in sample[1:]]
        measured = pulse(r,h,1)
        times = [transit(a,b,v) for a,b,v in zip(r[:-1],r[1:],h,strict=True)]
        for name,intervals in zip(("early","radial_early"),zip(*times),strict=True):
            if measured[name]!=float(row[name]):
                raise ValueError("Changed pulse result")
            error = abs(measured[name]-partial_fractions(intervals,measured["light_s"]))
            # The Poisson recursion takes a multiply and divide per event.
            # Allow two unit roundoffs per expected event plus the tail bound.
            mean = measured["light_s"]/min(intervals)
            if error>(1+mean)*ulp(1.):
                raise ValueError("Independent arrival probabilities disagree")
            errors.append(error)
    if len(errors)!=22:
        raise ValueError("Expected two methods at each of eleven snapshots")
    print(len(errors),"independent pulse comparisons, largest difference",max(errors))


class OpticalTest(unittest.TestCase):
    def test_equal_and_unequal_cells(self):
        self.assertAlmostEqual(escaped([1.,1.],2.),1-3*exp(-2.),places=14)
        self.assertAlmostEqual(escaped([1.,2.],2.),1-2*exp(-1.)+exp(-2.),places=14)
        self.assertEqual(escaped([1.,2.],0.),0.)
        self.assertRaises(ValueError,escaped,[0.],1.)
        self.assertRaises(ValueError,transit,1.,2.,-1.)

    def test_spherical_storage(self):
        # Integral over [1,2] of r² divided by the outer r².
        donor,radial = transit(1.,2.,1.)
        self.assertAlmostEqual(C*donor,7/12)
        self.assertEqual(radial,1/C)
        coarse,fine = (pulse([1.,2.,4.],[1.,1.],n) for n in (1,16))
        self.assertAlmostEqual(C*fine["radial_s"],3.)
        self.assertLess(coarse["donor_s"],fine["donor_s"])
        self.assertLess(fine["donor_s"],fine["light_s"])
        self.assertLess(fine["sigma_s"],coarse["sigma_s"])

    def test_distinct_rates(self):
        # Partial fractions of the product of the 19 Laplace transforms.
        # This expression is independent of the Poisson iteration.
        r = [1.295**i for i in range(20)]
        intervals = [transit(a,b,0.997)[0] for a,b in zip(r,r[1:])]
        t = (r[-1]-r[0])/C
        self.assertAlmostEqual(escaped(intervals,t),partial_fractions(intervals,t),places=13)


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--archive":
        archived(Path(sys.argv[2]))
        del sys.argv[1:]
    unittest.main()
