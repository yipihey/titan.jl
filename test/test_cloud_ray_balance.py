from decimal import Decimal as D, localcontext
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ray_balance import balance, weights


class RayVolumes(unittest.TestCase):
    def test_cylinder_and_turning_rays(self):
        # z at b=3 is 4 for a sphere of radius 5. The part of the
        # outer shell outside the cylinder thus takes 64/98 of its volume.
        w = weights([0,3,5])
        self.assertEqual(w,[[(0,D("0.5"))],[(1,D(17)/98),(2,D(32)/98)]])
        z = [D(0)]*3
        columns = [[D(0),D(0),D(2)],z,z,z]
        out = balance(D(1),w,columns,[1,1],[0,0])
        self.assertEqual(out["peak_zone"],2)
        self.assertEqual(out["relative_gap"],-64/98)
        self.assertEqual(out["centre_gap_B"],0)

    def test_both_storage_remainders(self):
        w = weights([0,1])
        e = 2.**-90
        cols = [[D(1)],[D(1)],[D(e)],[D(e)]]
        with localcontext() as ctx:
            ctx.prec = 80
            self.assertEqual(balance(D(1),w,cols,[2],[e])["relative_gap"],0.)
            self.assertEqual(balance(D(1),w,cols,[2],[0])["relative_gap"],-e/2)
            cols[0][0],cols[2][0] = D(-1),D(-e)
            with self.assertRaises(ValueError):
                balance(D(1),w,cols,[2],[0])

    def test_stretched_grid(self):
        with localcontext() as ctx:
            ctx.prec = 80
            for shell in weights([0,1,10**5,10**11]):
                self.assertLess(abs(sum(2*w for _,w in shell)-1),D("1e-70"))
        for grid in ([1,2],[0,0,1],[0,2,1]):
            with self.assertRaises(ValueError):
                weights(grid)


if __name__=="__main__":
    unittest.main()
