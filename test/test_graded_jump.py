"""Check moving-frame fluxes against a known shock and archived states."""
from math import sqrt
from pathlib import Path
from statistics import median
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_jump import R_SUN, compare, crossing, read

DATA = ROOT/"docs/verification/graded-start/quarter/sonic/dense/jump"


class MovingJump(unittest.TestCase):
    def test_mach_three(self):
        # gamma=5/3. Upstream Mach 3 gives density ratio 3 and pressure ratio 11.
        for speed in (0.,-2.,1.5):
            for zero in (0.,-10.):
                outer = dict(u=speed-3,rho=1,p=.6,e=zero+.9,cs=1.)
                inner = dict(u=speed-1,rho=3,p=6.6,e=zero+3.3,cs=sqrt(11/3))
                jump = compare(inner,outer,speed)
                for key in ("mass","momentum","energy"):
                    self.assertAlmostEqual(jump[key],0.,places=14)
                self.assertEqual(jump["outer_mach"],3.)
                self.assertAlmostEqual(jump["inner_mach"],sqrt(3/11))
                self.assertNotEqual(compare(inner,outer,speed+1)["mass"],0)

    def test_crossing(self):
        z = [dict(r=i,u=-v,cs=2.) for i,v in enumerate((1.,1.5,3.,4.),1)]
        self.assertAlmostEqual(crossing(z,4),2+1/3)
        with self.assertRaises(ValueError):
            crossing(z,3)

    def test_moving_frames(self):
        history = read(DATA.parent/"history.csv")
        for n,count in ((101,36),(137,27),(209,54)):
            steps = {r["step"]:r for r in history if r["nz"]==n}
            rows = read(DATA/f"{n}.csv")
            self.assertEqual(len(rows),2*count)
            self.assertEqual([(r["step"],r["offset"]) for r in rows],
                             [(s,o) for s in list(steps)[1:-1] for o in (0,1)])
            for j,r in enumerate(rows):
                k = r["step"]
                self.assertEqual(r["face"],steps[k]["sonic"])
                self.assertLessEqual(r["r_solar"],steps[k]["sonic_Rsun"])
                self.assertLess(r["mass_speed"],min(r["left"],r["right"]))
                if j>=2:
                    v = R_SUN*(r["r_solar"]-rows[j-2]["r_solar"])/steps[k]["dt"]
                    self.assertEqual(v,r["left"])
                    self.assertEqual(v,rows[j-2]["right"])
                a,b = steps[k]["dt"],steps[k+1]["dt"]
                self.assertEqual((b*r["left"]+a*r["right"])/(a+b),r["speed"])
                inner,outer = [{key.removeprefix(p):v for key,v in r.items() if key.startswith(p)}
                               for p in ("inner_","outer_")]
                for key,value in compare(inner,outer,r["speed"]).items():
                    self.assertEqual(r[key],value)
                forced = compare(inner,outer,r["mass_speed"])
                self.assertAlmostEqual(forced["mass"],0,places=12)
                # Independent momentum difference after eliminating speed.
                expected = (inner["p"]-outer["p"] -
                    (inner["u"]-outer["u"])**2/(1/outer["rho"]-1/inner["rho"]))
                scale = max(s["p"]+s["rho"]*(s["u"]-r["mass_speed"])**2 for s in (inner,outer))
                self.assertAlmostEqual(expected/scale,forced["momentum"],places=13)
            if n==209:
                for offset,expected in enumerate((.190,.443)):
                    self.assertAlmostEqual(median(abs(r["mass"]) for r in rows[offset::2]),
                                           expected,places=3)
