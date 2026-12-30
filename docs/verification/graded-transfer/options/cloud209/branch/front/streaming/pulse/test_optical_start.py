import unittest
from math import pi

from optical_start import C, LSUN, verify


class StartTest(unittest.TestCase):
    def test_analytic_residual(self):
        # First sphere has mean area equal to one third of the outer area.
        a = dict(shell=1,r=1.,h=.5,E=LSUN/(4*pi*C),wt=.25,power=0.,row=-.125)
        b = dict(a,row=-.0625)
        row, = verify([a],[b])
        self.assertAlmostEqual(row["delta"],.0625)
        for bad in [dict(b,wt=.5),dict(b,row=.125),dict(b,E=2*a["E"])]:
            with self.assertRaises(ValueError):
                list(verify([a],[bad]))

    def test_untouched_rows(self):
        for h,wt in ((-.5,1.),(1.,0.),(0.,1.)):
            a = dict(shell=1,r=1.,h=h,E=1.,wt=wt,power=1.,row=1.)
            row, = verify([a],[a])
            self.assertEqual(row["predicted"],0.)


class SourceTest(unittest.TestCase):
    def test_conservative_difference(self):
        from optical_start import forcing
        faces = [dict(r=r,E=2.,wt=1.) for r in (1.,2.,4.)]
        delta = [dict(delta=x) for x in (1.,3.,1.)]
        rows = list(forcing(faces,delta,5.))
        self.assertEqual(rows[0]["rate_erg_s"],2*LSUN)
        self.assertEqual(sum(r["rate_erg_s"] for r in rows),0.)
        faces[1]["wt"] = .5
        self.assertEqual(list(forcing(faces,delta,5.)),[])
