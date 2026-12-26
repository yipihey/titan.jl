from math import isclose, sqrt
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_retreat import WINDOWS, bdf_density_residual, budget, matched, table

DATA = ROOT/"docs/verification/collapse-clock/front/paired/retreat"


class Retreat(unittest.TestCase):
    def test_uniform_contraction(self):
        # u=-2r gives -div(u)=6 and no advection for uniform density.
        r = [0.,1.,2.,4.,8.]
        z = dict(r=r,rho=[3.]*4,u=[-2*x for x in r])
        b = budget(z,1,3)
        self.assertAlmostEqual(b["rate"],6.)
        self.assertAlmostEqual(b["compression"],6.)
        self.assertAlmostEqual(b["advection"],0.)
        with self.assertRaises(ValueError):
            budget(z,3,3)

    def test_linear_density_in_time(self):
        g = 2-sqrt(2)
        e = dict(family="rho",before=4.,mid=4.-g,after=3.,dt_s=2.)
        self.assertAlmostEqual(bdf_density_residual(e,-1/6),0.)
        self.assertGreater(abs(bdf_density_residual(e,1/6)),0.1)

    def test_fixed_shell_history(self):
        history = table(DATA/"history.csv")
        targets = table(DATA/"matched.csv")
        self.assertEqual(len({(r["fixed_left"],r["fixed_right"]) for r in history}),1)
        for (run,n,start,stop),count in zip(WINDOWS,(0,11,17),strict=True):
            rows = [r for r in history if int(r["run"])==run]
            self.assertEqual([int(r["step"]) for r in rows],list(range(start+1,stop+1)))
            for a,b in zip(rows,rows[1:]):
                self.assertEqual(a["sha"],b["start"])
            driven = [r for r in rows if r["family"]=="rho"]
            self.assertEqual(len(driven),count)
            for r in driven:
                self.assertEqual(float(r["weight"]),1.)
                self.assertLess(abs(float(r["bdf"])),2e-16)
                self.assertLess(float(r["change"]),0.)
                self.assertGreater(float(r["compression"]),float(r["old_compression"]))
                self.assertLess(float(r["rate"]),float(r["old_compression"])+float(r["old_advection"]))
                self.assertLess(float(r["inner"]),float(r["outer"]))
                self.assertLess(float(r["outer"]),0.)
            numbers = [{k:float(r[k]) for k in ("run","step","initial","central","elapsed","dt",
                        "fixed_mass","fixed_rate","fixed_compression","fixed_advection")} for r in rows]
            for a,b in zip(matched(numbers),[r for r in targets if int(r["run"])==run],strict=True):
                self.assertTrue(all(isclose(v,float(b[k]),rel_tol=1e-14) for k,v in a.items()))
