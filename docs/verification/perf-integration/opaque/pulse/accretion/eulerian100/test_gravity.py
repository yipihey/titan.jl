"""Run with python3 -B -m unittest test_gravity from this directory."""
import math
import unittest
from pathlib import Path

from compare import rows
from gravity import G, audit, graded_face
from regroup import restrict


class WorkTests(unittest.TestCase):
    def setUp(self):
        r = [0., 1., 2., 4., 7., 12.]
        rho = [7., 5., 3., 2., 1.]
        m = [0.]
        for k, d in enumerate(rho):
            m.append(m[-1]+4*math.pi/3*d*(r[k+1]**3-r[k]**3))
        self.data = m, r, [0., -1., .5, -2., 1., 0.], rho

    def test_linear_reconstruction(self):
        r = self.data[1]
        rc = [(a+b)/2 for a,b in zip(r,r[1:])]
        q = [10-.125*x for x in rc]
        for speed in (-1, 1):
            self.assertEqual(graded_face(q,r,rc,speed,2), 10-.125*r[2])

    def test_static_and_closed_derivative(self):
        m, r, u, rho = self.data
        self.assertEqual(audit(m,r,[0.]*len(r),rho,range(1,5)), (0.,)*4)
        # Isolate one face. Perturb only its enclosed mass, recomputing
        # both adjacent cell masses and all nodal binding energies.
        def binding(delta):
            mass = m.copy()
            mass[2] += delta
            phi = [0.] + [-G*a/b for a,b in zip(mass[1:], r[1:])]
            return sum((b-a)*(c+d)/2 for a,b,c,d in zip(mass,mass[1:],phi,phi[1:]))
        flux = 4*math.pi*r[2]**2*u[2]*graded_face(rho,r,[.5,1.5,3.,5.5,9.5],u[2],2)
        _, rate, _, _ = audit(*self.data, [2])
        self.assertTrue(math.isclose(rate, (binding(-flux)-binding(flux))/2, rel_tol=1e-10))

    def test_restriction(self):
        m, r, u, rho = restrict(self.data, 2, 1)
        for actual, source in zip((m,r,u), self.data):
            self.assertEqual(actual, [source[i] for i in (0,2,4,5)])
        self.assertAlmostEqual(rho[0], (7+5*7)/8)

    def test_partition(self):
        root = Path(__file__).parent
        regions = list(rows(root/"gravity.csv"))
        native = [x for x in rows(root/"regroup.csv") if x["stride"] == "1"]
        self.assertEqual(len(native), 22)
        for row in native:
            parts = [x for x in regions if x["nz"] == "209" and x["step"] == row["step"]]
            self.assertEqual(len(parts), 3)
            for key in ("force_power", "binding_rate", "gap", "abs_gap"):
                self.assertTrue(math.isclose(sum(float(x[key]) for x in parts),
                                             float(row[key]), rel_tol=1e-11))
