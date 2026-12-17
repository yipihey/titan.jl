"""Test the LW stopping diagnostic where some corrections really are avoidable."""
import csv
import math
from pathlib import Path
import sys
import tempfile
import unittest

from publish_ion_mesh import track_lw
from check_ion_dynamics import tractions
from check_front_prefix import require_endpoint, study


def compare_prefix(view,reference):
    """Check the binary reduction against pre-existing raw-step reports."""
    def rows(path):
        with path.open() as f:
            return list(csv.DictReader(f))
    with tempfile.TemporaryDirectory() as root:
        out=Path(root)/"sample"
        study(view,100000.,out)
        rms=rows(out/"rms.csv")
        expected=rows(reference/"rms.csv")
        assert len(rms)==18 and all(row in expected for row in rms)
        peaks={(x["case"],x["k"]):x for x in rows(reference/"peaks.csv")}
        inner=rows(out/"inner.csv")
        assert len(inner)==40
        for x in inner:
            y=peaks[x["case"],x["k"]]
            assert all(x[k]==y[k] for k in ("step","time","positive","u_max","u_min"))
        trials=rows(reference/"attempts.csv")
        for x in rows(out/"steps.csv"):
            accepted=[r for r in trials if r["case"]==x["case"] and r["accepted"]=="True"]
            rejected=[r for r in trials if r["case"]==x["case"] and r["accepted"]=="False"]
            assert (len(accepted),len(rejected))==(int(x["count"]),int(x["rejected"]))
            for key,field,series in (("work","above_target",accepted),("lw_largest","lw_largest",accepted),
                                     ("lw_alone","lw_alone",accepted),("retry_above","above_target",rejected),
                                     ("retry_lw_alone","lw_alone",rejected)):
                assert sum(int(r[field]) for r in series)==int(x[key])


class LWWork(unittest.TestCase):
    def test_exact_endpoint(self):
        require_endpoint((2.,0.),2.,0)
        for time,low,extra in ((2.,math.ulp(2.)/4,0),(2.,0.,8),(3.,0.,0)):
            with self.assertRaises(ValueError):
                require_endpoint((time,low),2.,extra)

    def test_nearly_balanced_midpoint_fluxes(self):
        # t8, step 458, shell 41. Compare to the two saved Julia stresses.
        h=dict(cqvis=4/3,cq2=1.,av_zone=2.)
        left,right,_,_=tractions(h,9313499598.403618,9572448743.582176,
                                6257.607036814325,5907.681090810028,.08900807528130808,
                                outer=False,match_flux=True)
        for force,want in ((left,4.568253844338888e24),(right,4.444675702565779e24)):
            self.assertTrue(math.isclose(force,want,rel_tol=64*sys.float_info.epsilon))

    def test_only_failing_equation(self):
        with tempfile.TemporaryDirectory() as root:
            run=Path(root)
            accepted=run/"step-1"
            retry=run/"rejected-1-1"
            accepted.mkdir()
            retry.mkdir()
            fields="row,score,other,force\n"
            # Ties pass. A failing mechanical row vetoes early exit, even
            # if LW is the only failing energy equation.
            (accepted/"newton.csv").write_text(fields+
                "14,1e-4,1e-8,1e-8\n"
                "14,1e-5,2e-8,0\n"
                "14,1e-6,0,2e-8\n"
                "13,2e-8,2e-8,0\n"
                "14,1e-8,0,0\n")
            # A stalled solve may lack a clock and a terminal correction.
            (retry/"newton.csv").write_text(fields+"14,2e-7,0,0\n14,2e-8,0,0\n")
            step=dict(step=1,attempt=2,work=4)
            self.assertEqual(track_lw(run,"m8",[step],[dict(largest=3)]),1)
            self.assertEqual((step["lw_largest"],step["lw_alone"]),(3,1))
            self.assertEqual((step["retry_above"],step["retry_lw_alone"]),(2,2))


if __name__=="__main__":
    if len(sys.argv)==3 and __debug__:
        compare_prefix(*map(Path,sys.argv[1:]))
    else:
        unittest.main()
