from math import pi
import unittest
from optical_transit import area, energy, fall, replay, split, C, LSUN


class Transit(unittest.TestCase):
    def test_sign_change(self):
        rows = [dict(seconds=0,a=2,b=1),dict(seconds=4,a=0,b=3)]
        self.assertEqual(area(rows,"a","b"),5)
        self.assertEqual(fall(rows,"a",1.5),(0,1,4))
        with self.assertRaises(ValueError):
            fall(rows+rows,"a",1.5)

    def test_subdivision(self):
        fine,u = split([1.,2.,5.],[3.,2.],4)
        for i,amount in enumerate([21.,234.]):
            for j in range(4*i,4*i+4):
                self.assertAlmostEqual((fine[j+1]**3-fine[j]**3)*u[j],amount/4)

    def test_steady_radial_beam(self):
        grid = [C,2*C,3*C]
        state = [LSUN/(4*pi*b*b*C) for b in grid[1:]]
        rows = [dict(step=i,seconds=i,L162=1.,L169=1.) for i in range(5)]
        out = replay(grid,state,rows,4)
        self.assertEqual([r["seconds"] for r in out],[2,3,4])
        for r in out:
            self.assertAlmostEqual(r["outer"],1.)
            self.assertAlmostEqual(r["delayed"],1.)

    def test_energy_cancellation(self):
        def row(t,y):
            return dict(seconds=t,L125=y,L162=y,L166=y,L169=y)
        a,b = [row(0,1.),row(2,3.)],[row(0,3.),row(2,1.)]
        for r in energy(a,b):
            self.assertEqual(r["integral_fraction"],0.)
            self.assertEqual(r["control_erg"],4*LSUN)
            self.assertEqual(r["unsigned_fraction"],.5)
