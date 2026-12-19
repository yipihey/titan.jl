"""Analytic aperture checks, including contracting and expanding gas."""
from math import pi
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from aperture_history import YEAR, crossing, intervals, series, timing
from check_aperture_turn import reversal, stress
from compare_cloud_states import shell_volume
from compare_projection_window import save


def history():
    # A large epoch and small intervals require the low clock word.
    def row(i,k,m):
        return dict(step=i,time_s=2.**50,time_lo_s=i/64,face=k,native=k,
                    r_Rsun=k,enclosed=m,T_c=10.,T_mass_K=9.,xH2_mass=.5,
                    u_outer_cm_s=i-1.25,static=.2,static_abs=.2,pressure=1.2,
                    radiation=0.,viscosity=0.,advection=0.,net=.2,net_absolute=.2)
    return [{1:row(i,1,m),2:row(i,2,10.+i)} for i,m in enumerate([1.,2.,1.5,1.,.5])]


class Apertures(unittest.TestCase):
    def test_elapsed_and_inflow(self):
        s = history()
        a = crossing(s,2,10.25)[0]
        b = crossing(s,2,13.75)[0]
        self.assertEqual(timing(a,b),(3.5/64,2/64,4/64))
        events,rates = intervals(s,2,[10.25,13.75],"test")
        self.assertEqual([r["fraction"] for r in events],[.25,.75])
        self.assertEqual(rates[1]["rate"],64*YEAR)
        self.assertEqual(rates[0]["dm"],-.625)
        for x in rates:
            self.assertLessEqual(x["rate_min"],x["rate"])
            self.assertGreaterEqual(x["rate_max"],x["rate"])

    def test_ambiguous_crossing_or_step(self):
        s = history()
        s[2][2]["enclosed"] = 10.
        with self.assertRaises(ValueError):
            crossing(s,2,10.5)
        with self.assertRaises(ValueError):
            intervals(history(),2,[10.5,11.5],"test")
        with self.assertRaises(ValueError):
            crossing(s,2,15.)

    def test_velocity_and_mass_maximum(self):
        s = history()
        a,b,f = reversal(s,1)
        self.assertEqual((a,b,f),(s[1],s[2],.25))
        with self.assertRaises(ValueError):
            reversal(s,2)
        s[3][1]["u_outer_cm_s"] = -1.
        with self.assertRaises(ValueError):
            reversal(s,1)

    def test_fixed_faces(self):
        s = history()
        with TemporaryDirectory() as d:
            p = Path(d)
            def write(name):
                save(p/name,[r for group in s for r in group.values()])
                return series(p/name)
            self.assertEqual(write("valid"),s)
            s[2][1]["r_Rsun"] = 1.1
            with self.assertRaises(ValueError):
                write("moved")
            s[2][1]["r_Rsun"] = 1.
            s[2][1]["time_lo_s"] = 0.
            with self.assertRaises(ValueError):
                write("clock")
            s.pop(2)
            with self.assertRaises(ValueError):
                write("gap")

    def test_half_dual_cell(self):
        # The inner sphere has zero stress. The next shell has q=48/7,
        # so the contribution from that shell is truncated at 1/8.
        r = [0.,1.,2.,3.]
        mass = [shell_volume(a,b) for a,b in zip(r,r[1:])]
        h = dict(cq1=0.,cq2=1.,av_zone=2.,cqvis=4/3,hydrostatic=False)
        stress_moment = 4*pi*1.5**3*48/7
        q = SimpleNamespace(config=dict(hydro=h),mass=mass,
                            state=dict(r=r,u=[0.,0.,-1.,0.],rho=[1.]*3),
                            frame=dict(mom_viscosity=[-stress_moment/((mass[0]+mass[1])/2)]))
        moment,heat = stress(q,1,1)
        self.assertAlmostEqual(moment,-stress_moment/8)
        self.assertEqual(heat,0.)
        q.frame["mom_viscosity"][0] *= -1
        with self.assertRaises(ValueError):
            stress(q,1,1)
