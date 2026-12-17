"""Analytic checks on the independent fixed-medium IR calculation."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ir_chords import chords, integrate, power_limits, report


class Chords(unittest.TestCase):
    def setUp(self):
        self.rows = []
        a = 0.
        for r in [.15,.4,.8,1.]:
            V = 4*math.pi/3*(r**3-a**3)
            self.rows.append(dict(r=r,V=V,bath=1.,chi=1.5,h=2.,emit=0.))
            a = r
        self.old = [0.]*20

    def test_bath(self):
        for zone in [1,2,3,4]:
            left,right,J,previous = integrate(self.rows,self.old,zone,0)
            self.assertEqual((left,right,previous),(0.,0.,0.))
            self.assertAlmostEqual(J,1.,places=14)

    def test_surface(self):
        # Uniform total source 1+offset. At the outer radius R=1,
        # outgoing minus incoming is offset*(1-exp(-2*a*mu)).
        # Integrate over projected area 2π mu dmu, a=2 per radius.
        for s in (.8,-.4):
            for x in self.rows:
                x["emit"] = 2*s
            exact = math.pi*s*(1-2*(1-5*math.exp(-4))/16)
            errors = []
            for count in (16,32,64,128):
                _,power,_,_ = integrate(self.rows,self.old,4,count)
                errors.append(abs(power/exact-1))
            self.assertLess(errors[-1],1e-5)
            self.assertTrue(all(y<x/3 for x,y in zip(errors,errors[1:])))

    def test_local_balance(self):
        old = [math.sin(i)*.25 for i in range(20)]
        for i,x in enumerate(self.rows):
            x["emit"] = .1*i
            x["chi"] = 2.**(4*i-5)
        for zone in (1,2,3,4):
            left,right,J,prev = integrate(self.rows,old,zone,0)
            if zone==1:
                self.assertEqual(left,0.)
            x = self.rows[zone-1]
            lhs = (J-x["bath"])*(x["chi"]+1/x["h"])
            rhs = x["emit"]+prev/x["h"]+(left-right)/x["V"]
            # Cancellation of the isotropic bath occurs before multiplying
            # by extinction. Compare on the total energy scale.
            self.assertAlmostEqual((lhs-rhs)/(x["chi"]+1/x["h"]),0.,places=14)

    def test_inner_surface(self):
        # Halve a unit bath's outward intensity at radius 0.8. Compute
        # the transmitted deficit on exact chords through the final shell.
        for x in self.rows:
            x.update(id=1,dt=1.,theta=1.,ok=True,E=1.,tau=0.,wt=1.,lab_c=0.)
        self.rows[-2]["lab_c"] = -.5*math.pi*.8**2
        result = report(self.rows,self.old,4,128)
        self.assertAlmostEqual(result["gain"],.5)
        # Separate midpoint integral in squared impact parameter.
        n = 32768
        p2 = (.8**2*(i+.5)/n for i in range(n))
        T = math.fsum(math.exp(-2*(math.sqrt(1-p)-math.sqrt(.8**2-p))) for p in p2)/n
        self.assertAlmostEqual(result["transmission"],T,places=5)
        change = self.rows[-2]["lab_c"]*(1-T)/(2*self.rows[-1]["V"])
        self.assertAlmostEqual(result["boundary_mean"],1+change,places=5)

    def test_free_radial_beam(self):
        # No emission or incident bath. A radial beam traversing the
        # shortest possible distance attains the continuous bound.
        for x in self.rows:
            x.update(lab_c=3.,bath=0.)
        bounds = power_limits(self.rows,self.old,4)
        self.assertAlmostEqual(bounds["continuous_limit_c"],3*math.exp(-.4))
        self.assertLess(bounds["native_limit_c"],bounds["continuous_limit_c"])
        self.assertEqual(bounds,power_limits(self.rows,self.old,4,outer_area=True))

    def test_short_transport_time(self):
        # Constant unit source function and a zero inner net power.
        # A radial outward field attains the exact weighted volume
        # integral. Both upper bounds must be at least that large.
        for x in self.rows:
            x.update(lab_c=0.,chi=0.)
        R,r = self.rows[-1]["r"],self.rows[-2]["r"]
        for a in (2.,10.,100.,1000.):
            self.rows[-1]["h"] = 1/a
            previous = power_limits(self.rows,self.old,4)["continuous_limit_c"]
            bound = power_limits(self.rows,self.old,4,outer_area=True)["continuous_limit_c"]
            # Integral of 4 pi a r² exp(-a (R-r)).
            def primitive(s):
                return 4*math.pi*(s*s-2*s/a+2/a**2)*math.exp(-a*(R-s))
            self.assertLessEqual(primitive(R)-primitive(r),bound)
            self.assertLessEqual(bound,previous)
        self.assertAlmostEqual(bound,4*math.pi*R*R,places=14)
        self.assertLess(bound,previous/50)

    def test_central_turn(self):
        # Mean half-chord in the central annulus is 2R/3.
        bound = power_limits(self.rows,self.old,1)
        radius = self.rows[0]["r"]
        power = math.pi*radius**2*(-math.expm1(-2*4*radius/3))
        self.assertAlmostEqual(bound["native_limit_c"],power,places=15)
        self.assertEqual(bound["source_in_c"],0.)

    def test_discrete_extremum(self):
        # Supply power on a single annulus. Propagate in both directions
        # with the physical source held fixed. Vary the outside
        # illumination, compensating it to keep the inner net fixed.
        self.rows[2]["lab_c"] = 1.
        bounds = power_limits(self.rows,self.old,4)
        r = [0.]+[x["r"] for x in self.rows]
        def advance(I,d):
            return 1+(I-1)*math.exp(-2*d)
        found = []
        for beam in range(3):
            for exterior in (0.,.1,2.):
                inward = 0.
                net = 0.
                for j in range(4):
                    (area,L), = chords(r,j,0)
                    net -= area*exterior
                    inward_I = advance(exterior,L[-1])
                    if j<3:
                        inward += area*inward_I
                    else:
                        net += area*advance(inward_I,L[-1])
                for j in range(3):
                    (area,L), = chords(r,j,0)
                    outward_I = (1+inward)/area if j==beam else 0.
                    net += area*advance(outward_I,L[-1])
                found.append(net)
        self.assertEqual(found.index(max(found)),0)
        self.assertAlmostEqual(max(found),bounds["native_limit_c"],places=14)


if __name__=="__main__":
    unittest.main()
