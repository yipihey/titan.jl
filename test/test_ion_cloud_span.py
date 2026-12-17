"""Analytic tests of the conditional transport response and segment indexing."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_ion_cloud_span import advance, stage


class CheckSpan(unittest.TestCase):
    def test_impulse(self):
        # Two shells. A unit negative residual propagates across a shared
        # face with conductance 2. The outer boundary loses half its inflow.
        state=advance([(0.,)*3]*2,[(2.,2.,2.,0.,-1.,True),(1.,1.,1.,0.,0.,False)])
        self.assertEqual(state,[(.5,)*3,(.5,)*3])
        # Compress, absorb, and close both boundaries. Energy in density
        # units doubles from compression, then halves from absorption.
        second=advance(state,[(1.,2.,0.,1.,0.,False),(.5,1.,0.,1.,0.,False)])
        self.assertEqual(state,second)

    def test_cancellation(self):
        # A relaxed defect cancels an incoming perturbation in the signed
        # solve, while the two unsigned sums retain both contributions.
        self.assertEqual(advance([(1.,1.,2.)],[(2.,2.,0.,0.,1.,True)]),[(0.,2.,3.)])
        self.assertEqual(advance([(0.,)*3],[(2.,2.,0.,0.,1.,False)]),[(0.,0.,1.)])
        with self.assertRaises(AssertionError):
            advance([(0.,)*3],[(1.,1.,-1.,0.,0.,True)])

    def test_segments(self):
        with TemporaryDirectory() as root:
            d=Path(root)
            a,b=d/"a",d/"b"
            for src,i in ((a,1),(b,2)):
                p=src/f"step-{i}/checkpoint"
                p.mkdir(parents=True)
                (p/"latest.toml").touch()
            self.assertEqual(stage(a,b,d/"ok"),2)
            self.assertTrue((d/"ok/step-2").samefile(b/"step-2"))
            for i in (1,3):
                (b/"step-2").rename(b/f"step-{i}")
                with self.assertRaises(AssertionError):
                    stage(a,b,d/f"bad-{i}")
                (b/f"step-{i}").rename(b/"step-2")
            (b/"attempt").mkdir()
            with self.assertRaises(AssertionError):
                stage(a,b,d/"partial")


if __name__=="__main__":
    unittest.main()
