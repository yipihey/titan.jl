import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from check_supported_history import follow_clocks, pulse


class SupportedHistory(unittest.TestCase):
    def setUp(self):
        home = TemporaryDirectory()
        self.addCleanup(home.cleanup)
        self.path = Path(home.name)
        # Same high word for two successive accepted times.
        self.high = float(2**54)
        with (self.path/"sequence.csv").open("w") as f:
            writer = csv.writer(f)
            writer.writerow(["step","goal","time_s","time_lo_s","dt_s"])
            for i in (1,2):
                writer.writerow([34+i,1,self.high,i,1])

    def test_follow_uses_both_clock_parts_and_every_accepted_step(self):
        times = [(self.high,1.),(self.high,2.)]
        self.assertEqual(follow_clocks(self.path,times[0]),times[:1])
        self.assertEqual(follow_clocks(self.path,times[1]),times)
        with self.assertRaisesRegex(ValueError,"No accepted step"):
            follow_clocks(self.path,(self.high,1.5))

    def test_pulse_preserves_signed_change_and_face_index(self):
        radii = [0.,1.,2.,3.]
        before = dict(r=radii,u=[0.,1.,2.,3.],rho=[4.,4.,4.],T=[2.,2.,2.])
        after = dict(before,u=[0.,-1.,-2.,1.],rho=[4.,4.,2.],T=[2.,2.,1.])
        with patch("check_supported_history.sequence",return_value=iter([(before,34,0),(after,35,0)])):
            record, = pulse(None,None,self.path,None,None,radii,35)
        self.assertEqual(record["peak_shell"],3)
        self.assertLess(record["dlnrho"],0)
        self.assertEqual(record["dlnT"],record["dlnrho"])
        self.assertEqual(record["reversing_faces"],2)
        self.assertEqual(record["relative_gap"],0.)
