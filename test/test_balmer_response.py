"""Independent controls for the fixed-reservoir hydrogen calculation."""
from math import fsum
from pathlib import Path
import unittest

from balmer_response import evaluate, iterate, jacobian, linear
from check_balmer_response import atoms, balance_error


DATA=Path(__file__).resolve().parents[1]/"docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/optical/phase/exchange/shell/populations"
GRID=dict(angles=3,pieces=4,panels=1)


class HydrogenResponse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.peaks={step:a for step,a,_ in atoms(DATA/"input",DATA.parent)}

    def test_balance(self):
        self.assertEqual(linear([[0.,1.],[2.,3.]],[1.,7.]),[2.,1.])
        with self.assertRaises(ValueError):
            linear([[1.,1.],[1.,1.]],[0.,1.])
        for a in self.peaks.values():
            y=[0.]*len(a.layers)
            self.assertLess(balance_error(a,a.base,y),1e-14)
            self.assertLess(max(abs(x/b-1) for x,b in zip(a.populations(y),a.base)),2e-11)
            self.assertEqual([q for q,_ in a.update(a.base)],list(a.layers))
            ion=fsum([v*float(a.p[i][-1]) for i,v in enumerate(a.base)] +
                     [-a.material["nHp"]*float(r) for r in a.p[-1]])
            self.assertAlmostEqual(ion/a.material["net_ion"],1.,delta=2e-11)

    def test_physical_domain(self):
        a=self.peaks[2313]
        with self.assertRaisesRegex(ValueError,"Negative radiation"):
            a.populations([-1.01]*14)
        with self.assertRaisesRegex(ValueError,"Unconverged"):
            iterate(a,GRID,1e-12,limit=1)

    def test_derivative(self):
        # Change all occupations in a direction with both signs. Compare
        # the full analytic response to a new pair of transfer solves.
        for step in (2257,2313):
            a=self.peaks[step]
            direction=[(-1.)**k*(k+1)/14 for k in range(14)]
            y=[0.1*t for t in direction]
            x,layers,rays,_=evaluate(a,y,GRID)
            jac=jacobian(a,y,x,layers,rays,GRID)
            h=2.**-15
            def residual(scale):
                return evaluate(a,[u+scale*v for u,v in zip(y,direction)],GRID)[-1]
            for row,p,m in zip(jac,residual(h),residual(-h),strict=True):
                value=fsum(u*v for u,v in zip(row,direction))
                self.assertAlmostEqual(value,(p-m)/(2*h),delta=1e-8)

    def test_branch(self):
        for step in (2257,2313):
            a=self.peaks[step]
            s=iterate(a,GRID,1e-12)
            trial=iterate(a,GRID,1e-12,y=[0.1]*14)
            self.assertLess(balance_error(a,s["x"],s["y"]),1e-14)
            self.assertLess(max(abs(x/t-1) for x,t in zip(s["x"],trial["x"])),1e-9)
            for (q,d),r,y in zip(s["layers"],s["rays"],s["y"],strict=True):
                self.assertAlmostEqual(q.line-d*y,r["net"],delta=2e-12*d)
                self.assertAlmostEqual(r["net"],r["deposit"]+r["inward"]+r["outward"],delta=1e-12)
