"""Validation of native stage rates and their mass-weighted contributions."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_stage_sources import CHANNELS, peak_lw, profile_round, read_stage, source_change


class StageRates(unittest.TestCase):
    def setUp(self):
        clock = dict(step="2",time_s="4",time_lo_s="0",dt_s="1")
        self.info = dict(clock,end_chem_g_s="6")
        row = dict(clock,stage="endpoint",dm="3",nH="4",dxH2_dt="2",
                   **dict.fromkeys(CHANNELS,"0"))
        self.rows = [dict(row,shell="1",neutral="6",hd="-2"),
                     dict(row,shell="2",dxH2_dt="0")]
        self.profile = {"logrho":[0.,0.]}
        for key in (*CHANNELS,"net"):
            value = {"neutral":6.,"hd":-2.,"net":4.}.get(key,0.)
            a,b = math.frexp(value)
            self.profile["frac_h2_rate_"+key] = [a,0.]
            self.profile["exp2_h2_rate_"+key] = [float(b),0.]

    def read(self):
        return read_stage(iter(self.rows),self.info,"endpoint",self.profile)

    def test_profile_and_zero_rates(self):
        central,gap,lw = self.read()
        self.assertEqual((central["net"],central["hd"],gap),(6.,-3.,0.))
        report = peak_lw(1,lw,lw,[0,0])
        self.assertEqual(report["lw_max_abs_x"],0.)
        self.assertEqual(report["lw_populated"],0)
        self.assertIsNone(report["lw_max_relative"])
        self.assertRaises(ValueError,peak_lw,1,lw,lw,[1])
        self.assertRaises(ValueError,peak_lw,1,lw,lw,[1,-1])
        self.assertEqual(profile_round(-math.nextafter(1.,0.)),-1.)
        self.assertEqual(profile_round(2.**-450),2.**-450)

    def test_rate_and_clock_mismatches(self):
        self.info["end_chem_g_s"]="5"
        self.assertRaisesRegex(ValueError,"tracer",self.read)
        self.info["end_chem_g_s"]="6"
        self.rows[1]["time_lo_s"]="0.01"
        self.assertRaisesRegex(ValueError,"out-of-order",self.read)
        self.rows[1]["time_lo_s"]="0"
        self.rows[1]["lw"]="1e-80"
        self.assertRaisesRegex(ValueError,"shell 2 channel lw",self.read)
        self.rows.pop()
        self.assertRaisesRegex(ValueError,"Missing",self.read)

    def test_lw_peak_uses_final_mass_and_both_stages(self):
        # The second shell changes sign. Its signed contribution is smaller
        # than the first, while the sum of absolute stage effects is larger.
        mid = [(1.,1.),(3.,-6.)]
        end = [(2.,1.),(8.,12.)]
        self.assertAlmostEqual(source_change(4.,2.,1.,1.),2.)
        self.assertLess(abs(source_change(4.,8.,-6.,12.)),2.)
        result = peak_lw(4.,mid,end,[0.01,0.5])
        self.assertEqual(result["lw_peak_zone"],2)
        self.assertAlmostEqual(result["lw_max_abs_x"],3/math.sqrt(2)+6*(1-1/math.sqrt(2)))
        self.assertEqual(result["lw_relative_zone"],1)
        self.assertAlmostEqual(result["lw_max_relative"],200.)


if __name__=="__main__":
    unittest.main()
