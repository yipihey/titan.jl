import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from refinement_faces import combine, transport


class RefinementFaces(unittest.TestCase):
    def test_multiple_accepted_steps_per_bin(self):
        # Constant powers on each substep, reversing between halves.
        def row(i,dt,p):
            return dict(bin=i,dt_used=dt,tr_inner_erg_s=1,end_inner_erg_s=1,
                        tr_outer_erg_s=p,end_outer_erg_s=p)
        data = [row(1,2,2),row(2,.5,-1),row(2,1.5,-3)]
        result = transport(data,dict(bins=2,heat_erg=5.))
        self.assertEqual(result["accepted"],3)
        for key,value in dict(inner_erg=4,outer_erg=-1,gross_outer_erg=9,
                              second_half_outer_erg=-5).items():
            self.assertAlmostEqual(result[key],value)
        single = transport(data[:1],dict(bins=1,heat_erg=-2.))
        self.assertIsNone(single["second_half_outer_erg"])
        for rows in (data[:-2],data[1:],data[::-1],[*data,row(2,0,1)]):
            with self.assertRaises(ValueError):
                transport(rows,dict(bins=2,heat_erg=5.))
        with self.assertRaisesRegex(ValueError,"balance"):
            transport(data,dict(bins=2,heat_erg=6.))

    def test_cancellation_uses_gross_energy(self):
        # One unit in the last place of the face integral can dominate
        # the net difference. A larger discrepancy must still be rejected.
        row = dict(bin=1,dt_used=1,tr_inner_erg_s=1,end_inner_erg_s=1,
                   tr_outer_erg_s=1,end_outer_erg_s=1)
        transport([row],dict(bins=1,heat_erg=math.ulp(2.)))
        for value in (17*math.ulp(2.),math.nan,math.inf):
            with self.assertRaisesRegex(ValueError,"balance"):
                transport([row],dict(bins=1,heat_erg=value))

    def test_compare_independent_replays(self):
        base = dict(step=222,bins=1,heat_erg=3)
        fine = dict(base,bins=4)
        mid = dict(base,bins=2)
        levels = {1:[base],4:[fine]}
        self.assertEqual(combine([levels,{1:[base],2:[mid]}]),[base,mid,fine])
        for bad in ({2:[mid]},{1:[dict(base,heat_erg=4)]},{1:[dict(base,step=221)]},
                    {1:[base],4:[mid]}):
            with self.assertRaises(ValueError):
                combine([levels,bad])


if __name__ == "__main__":
    unittest.main()
