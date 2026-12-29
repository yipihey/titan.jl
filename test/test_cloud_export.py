from pathlib import Path
import struct
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_cloud_export import check_perf, frame_columns, window


class ExportTests(unittest.TestCase):
    def test_field_order(self):
        fields = [("xH2","fraction"),("logrho","density"),("logT","temperature")]
        raw = struct.pack("<6f",.1,.9,0,-1,1,2)
        self.assertEqual(frame_columns(fields,2,raw)["logrho"],struct.pack("<2f",0,-1))
        with self.assertRaises(ValueError):
            frame_columns(fields,2,raw[:-1])

    def test_precision_and_rejections(self):
        solver = dict(dt_s=3.,time_s=1e14,time_lo_s=.003,newton=8,error_estimate=.42,
                      rejected_newton=0,rejected_error=1,mode="trbdf2",wall_s=72.114)
        perf = dict(dt_s=3.,t_s=1e14,time_lo_s=.003,newton_iters=8,err_est=.42,rej_newton=0,
                    rej_err=1,mode="trbdf2",wall_s=72.11,rho_c=.1,T_c=114166.39)
        data = dict(T=[114166.391],rho=[.1])
        check_perf(1,perf,solver,data)
        for key in ("time_lo_s","rej_err","wall_s","T_c"):
            with self.assertRaises(ValueError):
                check_perf(1,{**perf,key:0},solver,data)

    def test_window(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/"history.csv"
            p.write_text("step,v\n1,2\n2,3\n3,4\n3,4\n")
            self.assertEqual(list(window(p,1,2)),[1,2])
            for first,last in ((1,3),(0,1)):
                with self.assertRaises(ValueError):
                    window(p,first,last)
