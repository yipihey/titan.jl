import math
import unittest
from copy import deepcopy

from grade import compare, project, shell_volume


def uniform(graded):
    # Keep common radii exact, even when the two stencils use different sums.
    r = [float(i) for i in range(210)]
    if graded:
        dx = math.log(148/140)/20
        for q in range(1,8):
            r[140+q] = 140*math.exp(dx*(q+3*q*q/16))
    else:
        for q in range(1,8):
            r[140+q] = 140*math.exp(math.log(148/140)*max(q,4*q-12)/20)
    return dict(r=r, m=[4*math.pi*x**3/3 for x in r], u=[0.]*210, rho=[1.]*209,
                T=[3.]*209, x_chem_2=[.5]*209, E_1=[2.]*209)


class GradeTests(unittest.TestCase):
    def test_uniform_state(self):
        for _,_,_,worst,band in compare(uniform(False),uniform(True)):
            self.assertAlmostEqual(worst,0.)
            self.assertAlmostEqual(band,0.)

    def test_weighting(self):
        a,b = shell_volume(0,1),shell_volume(1,2)
        x = dict(r=[0,1,2],m=[0,7*a,7*a+b],rho=[7.,1.],u=[0,1,2],
                 T=[3.,5.],x_chem_2=[0.,1.],E_1=[3.,5.])
        z = project(x,[0,2])
        for key,value in dict(T=4.,x_chem_2=.5,E_1=4.75,u=2.,rho=1.75).items():
            self.assertAlmostEqual(z[key][0],value)

    def test_displaced_face_or_changed_mass(self):
        a,b = uniform(False),uniform(True)
        for field,i in (("r",100),("r",144),("m",101),("m",144)):
            bad = deepcopy(b)
            bad[field][i] += .1
            with self.assertRaises(ValueError):
                list(compare(a,bad))

    def test_signed_delta(self):
        a,b = uniform(False),uniform(True)
        b["T"][140:148] = [1.5]*8
        b["u"][148] = -2.
        rows = {key:(l,h,diff,band) for key,l,h,diff,band in compare(a,b)}
        self.assertEqual(rows["u"],(141,148,-2.,-2.))
        self.assertAlmostEqual(rows["T"][3],-.5)
