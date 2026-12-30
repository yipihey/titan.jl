import math
import unittest

from frozen_ramp import project
from outward import compare, extend
from spacing import profile, H


class OutwardGrid(unittest.TestCase):
    def setUp(self):
        self.r = [math.exp(H*(j-144)*(1 if j<=144 else 4)) for j in range(210)]
        self.data = profile(self.r,.01)

    def test_unchanged_boundaries(self):
        for blocks in (1,2,3):
            for graded in (False,True):
                r = extend(self.r,blocks,graded)
                self.assertEqual(len(r),210+3*blocks)
                self.assertEqual(r[:145],self.r[:145])
                self.assertEqual(r[144+8*blocks:],self.r[144+5*blocks:])
                if graded:
                    for i in range(8*blocks):
                        w = math.log(r[145+i]/r[144+i])
                        self.assertAlmostEqual(w/H,1+3*(i+.5)/(8*blocks))
                trial = project(self.data,r,"infall")
                for a,b in zip(trial,profile(r,.01)):
                    for x,y in zip(a,b):
                        self.assertTrue(math.isclose(x,y,rel_tol=1e-12))

    def test_fixed_interval(self):
        rows = list(compare(self.data))
        self.assertEqual(len(rows),13)
        self.assertEqual(len({row[3] for row in rows}),1)


class InitialCheck(unittest.TestCase):
    def test_new_mesh(self):
        from outward_check import verify
        r = [0.] + [math.exp(H*(j-144)*(1 if j<=144 else 4)) for j in range(1,210)]
        def cloud(grid):
            return [x**3 for x in grid],grid,[-x for x in grid]
        base = cloud(r)
        for n in (1,2,3):
            trial = cloud(extend(r,n,True))
            self.assertEqual(verify(base,trial,n)["common_nonzero_faces"],210-5*n)
            trial[0][144] *= 1.001
            with self.assertRaisesRegex(ValueError,"initial grid mismatch"):
                verify(base,trial,n)
            with self.assertRaisesRegex(ValueError,"initial grid mismatch"):
                verify(base,cloud(extend(r,n,False)),n)

    def test_ambiguous_driver(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from profiles import checkpoint
        with TemporaryDirectory() as d:
            folder = Path(d)/"ck"
            folder.mkdir()
            for width in (7,9):
                (folder/f"ck_{0:0{width}d}.h5").touch()
            with self.assertRaisesRegex(ValueError,"expected one checkpoint"):
                checkpoint(Path(d),0,218,("r",))
