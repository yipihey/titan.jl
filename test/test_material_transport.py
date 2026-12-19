"""Independent material flux checks on the saved collapse stencils."""
import csv
from fractions import Fraction
import io
import math
from types import SimpleNamespace
import unittest

from check_graded_clock import contraction, correction, freefall, pace, sphere
from check_core_balance import motion
from compare_cloud_forces import moment_weights
from compare_cloud_states import shell_volume
from material_transport import reconstruct, samples, steady_flux
from test_accretion_retry import REPORT

ROOT = REPORT/"material"


class Transport(unittest.TestCase):
    def test_acceleration_difference(self):
        def row(i,h,g,rate):
            return dict(face=i,r_cm=i,u_cm_s=h*i,h_s=h,g_cm_s2=g,velocity_rate=rate)
        # Halving the velocity gradient in two seconds at both radii.
        a,b=row(1,-4.,2.,.5),row(2,-4.,4.,.5)
        x,y=row(1,-2.,4.,.25),row(2,-2.,8.,.25)
        change=motion(a,b,x,y,2.)
        self.assertAlmostEqual(change["measured"],1/3)
        self.assertEqual(change["measured_gap"],0.)
        self.assertEqual(change["endpoint_gap"],0.)
        y.update(h_s=-3.,u_cm_s=-6.,velocity_rate=0.)
        self.assertAlmostEqual(motion(a,b,x,y,2.)["measured_gap"],1/6)
        self.assertAlmostEqual(motion(a,b,x,y,2.)["endpoint_gap"],1/6)
        with self.assertRaises(ValueError):
            motion(a,b,y,x,2.)
        with self.assertRaises(ValueError):
            motion(a,b,x,y,0.)

    def test_uniform_response(self):
        # Fixed aperture and exact logarithmic midpoints on two grids.
        def grid(count):
            return [0.]+[2.**(i/count) for i in range(7*count+1)]
        before=None
        for count in (1,2,4):
            r=grid(count)
            last=5*count+1
            adv,pres=sphere(r,last)
            self.assertEqual(adv["r_cm"],32.)
            if count==1:
                self.assertAlmostEqual(adv["first"],1.875)
                self.assertAlmostEqual(pres["first"],27/35)
            error=adv["integrated"]-1,1-pres["integrated"]
            self.assertGreater(min(error),0)
            if before:
                for coarse,fine in zip(before,error):
                    self.assertLess(2*fine,coarse)
            before=error
            mass=[shell_volume(a,b) for a,b in zip(r,r[1:])]
            s=SimpleNamespace(mass=mass,state=dict(r=r,u=[-x for x in r]))
            moment=math.fsum(w*x for w,x in zip(moment_weights(s,last),r[1:]))
            rates=contraction(s,last,-moment)
            self.assertEqual(rates["slope_spread"],0.)
            self.assertAlmostEqual(rates["observed"],1.)
            self.assertAlmostEqual(rates["homologous"],adv["integrated"])
            s.state["u"][last+1]=0.
            self.assertIsNone(contraction(s,last,-moment)["observed"])

    def test_homologous_flow(self):
        # Uniform density and u = h r imply dM/dt = -3 h M, even at the origin.
        r=[0.,1.,2.,3.,5.,9.,11.]
        rho=7.
        mass=[rho*shell_volume(a,b) for a,b in zip(r,r[1:])]
        for h in (-2.,0.,1.5):
            s=SimpleNamespace(mass=mass,state=dict(r=r,rho=[rho]*len(mass),u=[h*x for x in r]))
            for last in (1,2,4):
                moment=math.fsum(weight*rad for weight,rad in
                                 zip(moment_weights(s,last),r[1:last+1],strict=True))
                for graded in (False,True):
                    term,inflow=correction(s,last,graded)
                    self.assertAlmostEqual(term/moment,3*h*h)
                    self.assertAlmostEqual(inflow/math.fsum(mass[:last]),-3*h)

    def test_contraction_reference(self):
        def bracket(n,t):
            return [dict(logn=n,time_s=t+offset) for offset in (-1.,0.,1.)]
        dt=2*(freefall(1e7)-freefall(1e8))
        x,y=bracket(7,10.),bracket(8,10.+dt)
        rates=pace(x,y)
        self.assertEqual(rates["ratio"],1.)
        self.assertLess(rates["lower"],rates["ratio"])
        self.assertGreater(rates["upper"],rates["ratio"])
        with self.assertRaises(ValueError):
            pace(y,x)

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
