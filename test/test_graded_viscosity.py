"""Independent limits and regression checks for the heating comparison."""
from math import fsum, pi, sqrt
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from graded_viscosity import R_SUN, Snapshot, compare, core_density, heat, moments, project, records

DATA = ROOT/"docs/verification/graded-start/quarter/sonic/dense/jump/layer/refinement"


class Viscosity(unittest.TestCase):
    def test_mass_projection(self):
        # Integral of q(m)=m on unequal shells. Only the middle shell has two neighbours.
        for linear in (False,True):
            result = project([0,1,3,4],[0.5,4,3.5],[0,1,2,3,4],linear)
            self.assertEqual(result,[0.5,1.5,2.5,3.5] if linear else [0.5,2,2,3.5])
            self.assertEqual(project([0,1,3,4],[0,-4,0],[1,2,3],linear),[-2,-2])
            with self.assertRaises(ValueError):
                project([0,1],[1],[0,2],linear)

    def test_mass_windows(self):
        data = records(DATA/"mass.csv")
        self.assertEqual(len(data),24)
        for linear in ("0","1"):
            def window(n):
                rows = [r for r in data if r["linear"]==linear and r["nz"]==n
                        and float(r["lo_Msun"])>=0.0018]
                self.assertEqual(len(rows),2)
                self.assertEqual(rows[0]["hi_Msun"],rows[1]["lo_Msun"])
                heat = sum(float(r["viscous"]) for r in rows)
                self.assertLess(abs(sum(float(r["stride2_viscous"]) for r in rows)/heat-1),0.001)
                return rows
            medium,fine = window("137"),window("209")
            self.assertLess(float(fine[0]["viscous"]),float(medium[0]["viscous"]))
            self.assertGreater(float(fine[1]["viscous"]),float(medium[1]["viscous"]))
            self.assertGreater(sum(float(r["source"]) for r in fine),
                               sum(float(r["source"]) for r in medium))

    def test_central_volume(self):
        self.assertEqual(core_density([dict(r=1,rho=9),dict(r=2,rho=1)]),2)
        with self.assertRaises(ValueError):
            core_density([dict(r=1,rho=1),dict(r=1,rho=9)])

    def test_signed_storage(self):
        # Endpoint powers are linear, so the trapezoid closes exactly here.
        samples = [Snapshot(i,i,22+i/10,[1,2],[2*i],0,str(i),
                            dict(transport=-10,source=2*i),i*i-10*i) for i in range(8)]
        for row in compare(samples):
            self.assertAlmostEqual(row["erg"],row["source"])
            self.assertAlmostEqual(row["source"]+row["transport"],row["stored"])

    def test_strain(self):
        a = dict(r=1,u=-1)
        b = dict(r=2,u=-2,rho=1)
        self.assertEqual(heat(a,b),0)  # Homologous compression
        b["u"] = -4
        # div = -45/(7 R), shear = -1.5/R, delta(u/r) = -1/R
        expected = (4/3)*4*(45/7)*1.5*4*pi*1.5**3*R_SUN**2
        self.assertAlmostEqual(heat(a,b)/expected,1)
        self.assertEqual(heat(dict(a,u=1),dict(b,u=4)),0)

    def test_uniform_layer(self):
        for radii,p in (([1,4],[3]),([1,2,4],[1,2])):
            self.assertEqual(moments(radii,p),(3,2.5,sqrt(0.75)))

    def test_linear_power(self):
        samples = [Snapshot(i,i,22+i/10,[1,2],[2*i],0,str(i)) for i in range(8)]
        for stride in (1,2):
            rows = list(compare(samples,stride))
            self.assertEqual(len(rows),6)
            self.assertAlmostEqual(rows[-1]["erg"],35)
        with self.assertRaises(ValueError):
            list(compare(samples[:3]+samples[4:]))

    def test_archive(self):
        rows = records(DATA/"matched.csv")
        self.assertEqual(len(rows),18)
        for r in rows:
            self.assertTrue(0<float(r["fraction"])<=1)
            self.assertTrue(float(r["erg_s"])>0)
            self.assertNotEqual(r["sha0"],r["sha1"])
        ends = [r for r in rows if r["logn"]=="22.6"]
        self.assertEqual([r["nz"] for r in ends],["101","137","209"])
        for r in ends:
            self.assertLess(abs(float(r["stride2_erg"])/float(r["erg"])-1),0.0014)
        self.assertAlmostEqual(float(ends[2]["erg"])/float(ends[1]["erg"]),0.853,places=3)

    def test_common_volume(self):
        rows = records(DATA/"common.csv")
        self.assertEqual(len(rows),45)
        for grid in ("101","137","209"):
            whole,*bands = [r for r in rows if r["nz"]==grid and r["logn"]=="22.6"]
            self.assertEqual([int(r["band"]) for r in bands],list(range(11,20)))
            self.assertEqual([whole["inner"]]+[r["outer"] for r in bands],
                             [r["inner"] for r in bands]+[whole["outer"]])
            for term in ("erg","source","transport","stored","gravity_work","compression"):
                self.assertAlmostEqual(fsum(float(r[term]) for r in bands)/float(whole[term]),1,places=12)
            # Observed envelope of the endpoint quadrature at the final crossing.
            mismatch = float(whole["source"])+float(whole["transport"])-float(whole["stored"])
            self.assertLess(abs(mismatch/float(whole["source"])),0.0016)
        for row in rows:
            terms = ("erg","kinetic","compression","gravity_work","convection",
                     "exchange","line","turbulent","conduction","remainder")
            scale = fsum(abs(float(row[k])) for k in terms)
            self.assertLessEqual(abs(fsum(float(row[k]) for k in terms)-float(row["source"])),
                                 1e-13*scale)
