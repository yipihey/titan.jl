"""Independent checks on the moving-marker screen and the fixed-shell mass budget."""
import csv
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_front_frame import measure, local_speeds, state

BASE = Path(__file__).resolve().parents[1]/"docs/verification/collapse-clock/front/paired"


class Marker(unittest.TestCase):
    def test_moving_jump(self):
        # Both sides carry 4 g/cm²/s inward for a front travelling at +2 cm/s.
        r = measure((4.,1.,2.),(1.,-2.,1.),2.)
        self.assertEqual(r["matching_speed"],2.)
        self.assertEqual(r["inner_flux"],r["outer_flux"])
        self.assertEqual((r["inner_mach"],r["outer_mach"]),(0.5,4.))
        with self.assertRaises(ValueError):
            measure((1.,1.,2.),(1.,-2.,1.),2.)

    def test_moving_zero(self):
        def profile(t):
            return [dict(r=i,cs=10.,u=-(10+i-2-t),rho=1.) for i in range(1,6)]
        p,q = profile(-0.25),profile(0.75)
        self.assertEqual(dict(local_speeds(p,q,2,0.25,1.)),dict(inside=6.957e10,outside=6.957e10))
        self.assertEqual(state(p,q,1,2,0.25),(1.,-9.5,10.))

    def test_archived(self):
        with (BASE/"frame.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        expected = {(grid,face,width,label) for grid,widths in (("coarse",(1,2)),("fine",(1,2,4)))
                    for width in widths for face in (15,16)
                    for label in ("mean","slow","fast","inside","outside")}
        self.assertEqual(len(rows),len(expected))
        self.assertEqual({(r["grid"],int(r["face"]),int(r["width"]),r["estimate"]) for r in rows},expected)
        for row in rows:
            r = {k:float(v) for k,v in row.items() if k not in ("grid","estimate")}
            self.assertTrue(0<r["weight"]<1)
            self.assertTrue(r["lo"]<r["radius"]<r["hi"])
            self.assertLess(abs(r["mass_defect"]),5.45e-5)
            for side,key in (("i","inner"),("o","outer")):
                self.assertTrue(math.isclose(r[key+"_flux"],r[key+"_mach"]*r["rho_"+side]*r["cs_"+side]))
            self.assertTrue(math.isclose(r["inner_flux"]-r["outer_flux"],
                            (r["speed"]-r["matching_speed"])*(r["rho_i"]-r["rho_o"])))
            if row["estimate"]=="mean":
                self.assertTrue(r["inner_mach"]<1<r["outer_mach"])
                self.assertGreater(r["inner_flux"],r["outer_flux"])
