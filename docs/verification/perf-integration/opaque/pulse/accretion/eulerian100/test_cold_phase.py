import unittest
from unittest.mock import patch

from cold_phase import crossing, delay_bounds, stage_series


class ColdPhase(unittest.TestCase):
    def test_clocks_and_temperature(self):
        points = [(0,10,1),(1,8,2),(3,7,3)]
        self.assertEqual(crossing(points,8,1),([1,8],2,1))
        self.assertEqual(crossing(points,2,0),([2,7.5],3,2))
        with self.assertRaises(ValueError):
            crossing(points,6,1)
        with self.assertRaises(ValueError):
            crossing(points+[(4,10,4),(5,7,5)],8,1)

    def test_order(self):
        a = [(5,10,1),(7,8,2)]
        b = [(2,10,1),(4,8,2)]
        self.assertEqual(delay_bounds(a,b,9),(3,1,5))
        self.assertEqual(delay_bounds(a,a,9),(0,-2,2))

    @patch("cold_phase.rows")
    def test_stage(self, rows):
        from pathlib import Path
        peak = dict(step="2",accepted="true",family="T",k="133",before="10",
                    after="8",mid="9",dt_s="2")
        rows.return_value = [peak]
        def stages():
            return list(stage_series(Path("."),[(5,10,1),(7,8,2)]))
        self.assertAlmostEqual(stages()[1][0],6.17157287525381)
        peak["before"]="12"
        with self.assertRaises(ValueError):
            stages()
        peak["k"]="142"
        self.assertEqual(len(stages()),2)
