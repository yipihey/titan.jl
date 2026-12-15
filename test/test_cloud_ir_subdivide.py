"""Check projected-volume quadrature and a closed-form scattering-free sphere."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ir_subdivide import angular_volume, geometry, maxima, resolve


class Subdivide(unittest.TestCase):
    def setUp(self):
        self.r = [0.,.1,.4,.65,1.]
        self.data = [dict(id=1,step=1,bath=1.,h=2.,chi=1.5,emit=0.,wt=0.,lab_c=0.,
                          r=b,V=4*math.pi/3*(b**3-a**3),J=1.,f=1/3,ray_c=0.,shift=0.,increment=0.)
                     for a,b in zip(self.r,self.r[1:])]

    def test_bath(self):
        for parts in (1,4,16,64):
            grid = geometry(self.r,parts,4)
            results = list(resolve(self.data,[0.]*20,grid,parts,4))
            self.assertEqual(len(results),4)
            for row in results:
                self.assertAlmostEqual(row["J"],1.,places=13)
                self.assertAlmostEqual(row["f"],1/3,places=13)
                self.assertEqual(row["ray_c"],0.)
                self.assertEqual(row["gain"],1.)

    def test_outer_flux(self):
        # For a unit source excess and effective opacity 2 the emergent
        # excess on the unit sphere is 1-exp(-4 mu). Integrate over area.
        for row in self.data:
            row.update(emit=2.,wt=1.)
        reference = math.pi*(1-2*(1-5*math.exp(-4))/16)
        error = []
        for parts in (4,16,64):
            grid = geometry(self.r,parts,4)
            surface = list(resolve(self.data,[0.]*20,grid,parts,4))[-1]
            error.append(abs(surface["ray_c"]/reference-1))
        self.assertTrue(error[0]>error[1]>error[2])
        # Midpoint annular means incur second-order errors in area
        # integration. Fourfold refinement should reduce them about 16x.
        self.assertTrue(12<error[1]/error[2]<20)

    def test_inconsistent_power(self):
        # A large prescribed net inward flux requires a negative
        # outgoing hemisphere. The diagnostic must fail explicitly.
        self.data[0]["lab_c"] = -1.
        with self.assertRaisesRegex(ValueError,"illumination"):
            list(resolve(self.data,[0.]*20,geometry(self.r,4,4),4,4))

    def test_remote_annulus(self):
        # At 10^12 beam radii, 1-mu² <= 10^-24. Projected volume
        # equals pressure volume to better than double precision.
        for a,b in ((0.,1.),(.5,1.)):
            expected = math.pi*(b*b-a*a)*1.e12
            self.assertAlmostEqual(angular_volume(a,b,1.e12,2.e12)/expected,1.,places=14)

    def test_common_flux_scale(self):
        records = [dict(id=2,shell=3,parts=n,f=.3,J=J,scaled_flux=flux,mean_change=0.)
                   for n,J,flux in [(1,2.,.5),(4,4.,.125)]]
        result = {r["field"]:r["peak"] for r in maxima(records)}
        self.assertEqual(result,dict(f=0.,J=.5,flux=.125,mean_change=0.))
        with self.assertRaises(ValueError):
            list(maxima(records+records))

    def test_grazing_annulus(self):
        a = 1-1.e-9
        z = math.sqrt((1-a)*(1+a))
        # Bound the denominator of z^4 / (a²+z²) by its end values.
        actual = angular_volume(a,1.,a,1.)
        lower = 2*math.pi*z**5/15
        self.assertLess(lower,actual)
        self.assertLess(actual,lower/(a*a))


if __name__=="__main__":
    unittest.main()
