"""Independent material flux checks on the saved collapse stencils."""
import csv
from fractions import Fraction
import io
import math
import unittest

from material_transport import reconstruct, samples, steady_flux
from test_accretion_retry import REPORT

ROOT = REPORT/"material"


class Transport(unittest.TestCase):
    def test_spherical_continuity(self):
        # Original aspect ratio at face 33, compared over one fixed shell.
        with (ROOT/"stencils.csv").open() as stream:
            row=next(r for r in csv.DictReader(stream) if r["step"]=="2332" and r["field"]=="rho")
        outer=float(row["r"])
        ratio=outer/(2*float(row["c1"])-outer)
        previous=None
        for n in (1,2,4,8):
            q=ratio**(1/n)
            inner=steady_flux(1.,q,0.)
            edge=steady_flux(ratio,q,0.)
            transition=steady_flux(1.,q,1.)
            end=steady_flux(ratio,q,1.)
            errors=[]
            for a,b,c,d in zip(inner,edge,transition,end,strict=True):
                # A power law gives the same bias at each logarithmic
                # face. A uniform addition leaves the slope unchanged.
                self.assertEqual(a,b)
                self.assertEqual(d-c,(1-a)*(Fraction(1,2)-1/(1+Fraction(ratio)**2)))
                errors.extend((abs(1-a),abs(d-c)))
            if previous:
                # Require improvement over first order under bisection.
                for old,new in zip(previous,errors):
                    self.assertLess(2*new,old)
            previous=errors

    def test_audit(self):
        with (ROOT/"cloud.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertTrue(rows)
        for row in rows:
            self.assertEqual(int(row["samples"]), 233300)
            if row["field"] in ("He", "baryon") or row["method"] == "original":
                continue
            self.assertEqual(int(row["outside"]), 0)
            if row["field"] != "energy":
                self.assertEqual(int(row["negative"]), 0)

    def test_flux(self):
        with (ROOT/"stencils.csv").open() as stream:
            rows = list(samples(stream))
        self.assertEqual([(s, j) for s, j, *_ in rows], [(70,24),(998,15),(1944,8),(2332,33)])
        with (ROOT/"flux.csv").open() as stream:
            data = list(csv.reader(stream))[1:]
        for row, saved in zip(rows, data, strict=True):
            self.assertEqual(list(row), list(map(float, saved)))
            before, after, density, energy = row[-4:]
            self.assertLessEqual(abs(after-before-density-energy),
                                 4*math.ulp(max(abs(before),abs(after))))

    def test_damaged_face(self):
        data = (ROOT/"stencils.csv").read_text()
        with self.assertRaises(AssertionError):
            list(samples(io.StringIO(data.replace("1.4968543379974146e10", "0.0"))))

    def test_linear(self):
        for u in (-1., 1.):
            row = dict(c0=0., c1=1., c2=4., c3=8., q0=-2., q1=1., q2=10., q3=22., r=2., u=u)
            self.assertEqual(reconstruct(row), (4,4))
