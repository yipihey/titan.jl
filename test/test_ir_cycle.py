"""Regression tests for clock alignment and the infrared cycle measurement."""
import unittest

from check_ir_cycle import cycle, amplitudes
from cloud_prefix import clock_after


def series():
    rows,signals=[],[]
    # A clock large enough for these subsecond intervals to depend on the low word.
    epoch=(2.**54,0.)
    elapsed=0.
    for i in range(19):
        h=(i%6+1)/16
        epoch=clock_after(epoch,h)
        elapsed+=h
        rows.append(dict(step=100+i,dt_s=h,time_s=epoch[0],time_lo_s=epoch[1],
                         mode="trbdf2",rejected_error=int(i%6==0),rejected_newton=0,
                         gmres=5,h2_transfers=3,error_estimate=.5))
        v=8+elapsed
        signals.append(dict(step=100+i,F32=v+i%2,E31=v,E32=v,T31=v,T32=v,rho32=v,u32=-v))
    return rows,signals


class TestCycle(unittest.TestCase):
    def test_unequal_sampling(self):
        rows,signals=series()
        phases=list(cycle(rows))
        self.assertEqual([r["retries"] for r in phases],[3,0,0,0,0,0])
        self.assertEqual([r["cycles"] for r in phases],[3]*6)
        values=list(amplitudes(rows,signals))
        self.assertEqual(len(values),21)
        for v in values:
            oscillating=v["field"]=="F32"
            self.assertEqual(v["reversals"],5 if oscillating else 0)
            self.assertEqual(v["excursion"],1. if oscillating else 0.)

    def test_exclude_prior_irregular_retries(self):
        rows,_=series()
        rows[4]["rejected_error"]=1
        self.assertEqual(next(cycle(rows))["first"],106)
        rows[12]["rejected_newton"]=1
        with self.assertRaises(AssertionError):
            list(cycle(rows))

    def test_missing_data_and_bad_clock(self):
        rows,signals=series()
        with self.assertRaises(AssertionError):
            list(amplitudes(rows,signals[1:]))
        rows[1]["time_lo_s"]+=.01
        with self.assertRaises(AssertionError):
            list(cycle(rows))


if __name__=="__main__":
    unittest.main()
