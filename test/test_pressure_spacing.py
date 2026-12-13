import math
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from pressure_spacing import measure


class PressureSpacing(unittest.TestCase):
    def setUp(self):
        # Face area equals dual mass. Unit pressure jump gives unit acceleration.
        area = 4*math.pi
        self.tick = math.ulp(1.5)
        self.snap = SimpleNamespace(time=2.,mass=[area/2,1.5*area],
            state=dict(r=[0.,1.,2.],rho=[3.,3.],T=[4.,4.]),
            frame=dict(mom_gravity=[-self.tick/64],mom_pressure=[0.]))
        self.rows = [dict(step=1,time_s=2.,zone=i,rho=3.,T_K=4.,pressure=1.5) for i in (1,2)]

    def test_sign_and_scale(self):
        for n in (-1,0,1):
            self.rows[1]["pressure"] = 1.5-n*self.tick
            self.snap.frame["mom_pressure"][0] = n*self.tick
            result = measure(self.snap,1,1,self.rows)
            self.assertEqual(result["jump_in_spacings"],n)
            self.assertEqual(result["spacing_over_balance"],64.)

    def test_reject_unmatched_endpoint_or_force(self):
        for change in (dict(time_s=1.),dict(T_K=5.),dict(zone=3),dict(pressure=1.5+self.tick)):
            with self.assertRaises(ValueError):
                measure(self.snap,1,1,[self.rows[0],dict(self.rows[1],**change)])
