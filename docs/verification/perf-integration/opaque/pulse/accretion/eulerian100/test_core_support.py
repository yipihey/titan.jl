import math
import unittest

from core_support import duration, limited
from graded_force_rate import inflow


class CoreSupport(unittest.TestCase):
    def test_duration(self):
        rows = [dict(step=i,dt_s=dt) for i,dt in enumerate((5.,1e-3,3.,4.),1)]
        self.assertEqual(duration(rows,1,3),3.001)
        for invalid in ([],rows[2:],rows+rows,rows[::-1],rows[:2]+[dict(step=3,dt_s=math.nan)]):
            with self.assertRaises(ValueError):
                duration(invalid,1,3)

    def test_uniform_inward_speed(self):
        # With no velocity gradient, changes in carried momentum come
        # entirely from changing dual mass. They cannot accelerate gas.
        r,u,d = [0.,1.,2.,4.,8.,16.],[0.,-2.,-2.,-2.,-2.,-2.],[8.,6.,4.,2.,1.]
        mdot,pdot = inflow(r,u,d,2)
        self.assertNotEqual(mdot,0.)
        self.assertEqual(pdot,mdot*u[2])
        self.assertEqual(limited(r,u,d,2),mdot*u[2])
        with self.assertRaises(ValueError):
            limited(r,[-x for x in u],d,2)

    def test_inward_scale(self):
        r,u,d = [0.,1.,2.,4.,8.,16.],[0.,-1.,-2.,-4.,-8.,-16.],[2.]*5
        for j in (1,2,3):
            self.assertAlmostEqual(limited(r,u,[6.]*5,j)/limited(r,u,d,j),3.)
