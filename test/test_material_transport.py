"""Independent material flux checks on the saved collapse stencils."""
import csv
import io
import math
import unittest

from material_transport import reconstruct, samples
from test_accretion_retry import REPORT

ROOT = REPORT/"material"


class Transport(unittest.TestCase):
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
