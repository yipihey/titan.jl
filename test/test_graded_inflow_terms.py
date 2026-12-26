from math import pi
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_inflow_terms import (M_SUN, R_SUN, YEAR, decompose, face_value, moments,
                                 spherical_centres, table)

DATA = ROOT/"docs/verification/graded-start/quarter/sonic/inflow"


class InflowTerms(unittest.TestCase):
    def test_volume_average(self):
        r = [0.,0.4,1.,1.25,2.]
        centres = spherical_centres(r)
        # Integrate (5-r) r² using Simpson's rule on each shell.
        def f(x):
            return (5-x)*x*x
        q = [(b-a)*(f(a)+4*f((a+b)/2)+f(b))/(2*(b**3-a**3)) for a,b in zip(r,r[1:])]
        for v in (-1.,1.):
            u = [v]*len(r)
            self.assertAlmostEqual(face_value(r,u,q,2,centres=centres),4.)
            self.assertNotAlmostEqual(face_value(r,u,q,2),4.)
        with self.assertRaises(ValueError):
            spherical_centres([0.,1.,1.])

    def test_covariance(self):
        factor = 4*pi*R_SUN**2*YEAR/M_SUN
        def sample(i,u,q):
            return dict(elapsed=i,central=2**i,speed=u,density=q,radius=1.,
                        rate=factor*u*q,rebinned=factor*u*q,centroid=factor*u*q)
        def mean(v):
            return moments([sample(i,u,q) for i,(u,q) in enumerate(v)],"central",2.,4.)
        a = mean([(2,2)]*3)
        b = mean([(1,3),(1,3),(3,1)])
        result = decompose(a,b)
        self.assertEqual(result["density_term"],0.)
        self.assertEqual(result["velocity_term"],0.)
        self.assertAlmostEqual(result["covariance"]/factor,-1.)
        with self.assertRaises(ValueError):
            decompose(a,b|dict(radius=2.))

    def test_archive(self):
        def key(r):
            return int(r["run"]),int(r["face"]),r["clock"]
        means = {key(r):{k:float(v) for k,v in r.items() if k!="clock"}
                 for r in table(DATA/"terms/moments.csv")}
        self.assertEqual(len(means),144)
        for r in table(DATA/"rates.csv"):
            ref = means[int(r["run"]),int(r["face"]),"central"]
            self.assertAlmostEqual(ref["rate"]/float(r["trapezoid"]),1.,places=13)
        terms = table(DATA/"terms/terms.csv")
        self.assertEqual(len({key(r) for r in terms}),96)
        for r in terms:
            run,face,clock = key(r)
            a,b = means[run-1,face,clock],means[run,face,clock]
            expected = decompose(a,b)
            for k,v in expected.items():
                self.assertAlmostEqual(v,float(r[k]),places=14)
            self.assertAlmostEqual(expected["reconstruction"]+expected["profile"],
                                   expected["change"],places=14)


if __name__=="__main__":
    unittest.main()
