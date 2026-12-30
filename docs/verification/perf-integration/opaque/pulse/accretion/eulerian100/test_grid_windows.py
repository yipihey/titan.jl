import unittest

from grid_windows import timing


class StepClocks(unittest.TestCase):
    def test_low_clock_and_mode(self):
        rows = [dict(step=i+1,mode="trbdf2",time_s=2**54,time_lo_s=i*.25,dt_s=.25)
                for i in range(3)]
        self.assertEqual(timing(rows,2,3,2**54),dict(start_tff=1.,end_tff=1.))
        for change in (dict(time_lo_s=0),dict(dt_s=.5),dict(mode="be"),dict(step=4)):
            with self.assertRaises(ValueError):
                timing(rows[:2]+[dict(rows[2],**change)],2,3,2**54)
