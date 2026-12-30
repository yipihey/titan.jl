from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import core_contraction as core
from contraction import enclosed


class CoreContraction(unittest.TestCase):
    def test_mass_inverse_including_faces(self):
        m, r = [0,2,5], [0,1,3]
        for target in (.2,2,4,5):
            self.assertAlmostEqual(enclosed(m,r,core.radius(m,r,target)),target)
        for target in (0,6):
            with self.assertRaises(ValueError):
                core.radius(m,r,target)

    def test_elapsed_and_first_density_are_distinct(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"steps_eulerian.csv").write_text("step,dt_s\n2,1\n3,4\n")
            (root/"solver.csv").write_text("step,dt_s\n2,2\n3,2\n4,2\n5,2\n")
            def track(densities):
                return [(i,d,1,None,0,root) for i,d in enumerate(densities,1)]
            with patch.object(core,"ANCHORS",(2,3)):
                result = list(core.pairs(track([1,2,3]),track([1,4,2,4,6])))
            self.assertEqual([(kind,t,s[0]) for a,kind,n,t,s in result if a==3],
                             [("anchor",4,3),("age",3,3),("age",5,4),
                              ("density",-1,1),("density",1,2)])
