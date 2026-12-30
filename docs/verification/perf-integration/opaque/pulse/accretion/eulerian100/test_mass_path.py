import unittest
from pathlib import Path

from compare import rows
from mass_path import bracket


class MassPaths(unittest.TestCase):
    def test_crossing(self):
        self.assertEqual(bracket(2.,6.,3.),.25)
        self.assertEqual(bracket(2.,6.,6.),1.)
        for a,b,t in [(1,2,1),(2,2,2),(2,1,1.5),(2,3,4)]:
            with self.assertRaises(ValueError):
                bracket(a,b,t)

    def test_saved_brackets(self):
        paths = {}
        for r in rows(Path(__file__).with_name("mass_path.csv")):
            paths.setdefault((r["source"],r["mass_Msun"]),[]).append(r)
        self.assertEqual(len(paths),3)
        for track in paths.values():
            self.assertEqual([int(r["shell"]) for r in track],list(range(148,132,-1)))
            times = [float(r["seconds"]) for r in track]
            self.assertEqual(times[0],0.)
            self.assertTrue(all(a<b for a,b in zip(times,times[1:])))
            for r in track:
                self.assertEqual(int(r["left"])+1,int(r["right"]))
                self.assertTrue(0<float(r["fraction"])<=1)
                a,b = sorted([float(r["T_left"]),float(r["T_right"])])
                self.assertTrue(a<=float(r["T_K"])<=b)
