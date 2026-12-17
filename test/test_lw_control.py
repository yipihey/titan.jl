"""Regression tests for radiation error decisions and replay provenance."""
import gzip
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_ir_restart import complete_attempts
from check_midpoint_groups import B, GAMMA, energies, save
from check_lw_linear import match_history
from check_lw_roundoff import curvature
from cloud_prefix import file_digest


class RadiationDecisions(unittest.TestCase):
    def test_sub_ulp_radiation_change(self):
        # Adding the offset first gives 1 at every stage. With just
        # the final energy nonzero, the (1-gamma) factors cancel.
        row = dict(before=0,mid=0,after=2.**-60,scale=1,weight=1,rtol=1,
                   step=1,k=1,value=0,emax=1)
        self.assertEqual(row["scale"]+row["after"],row["scale"])
        result = curvature(row)
        self.assertEqual(result["decimal"],row["after"]/3)
        self.assertEqual(result["log1p"],result["decimal"])
        self.assertEqual(curvature(dict(row,after=0))["log1p"],0)

    def test_replay_requires_both_endpoints(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"ck").mkdir()
            origin = root/"provenance.json"
            origin.write_text("{}")
            history = root/"history.gz"
            with gzip.open(history,"wt") as f:
                print(json.dumps(dict(end=2,provenance=file_digest(origin))),file=f)
                for i in range(3):
                    path = root/"ck"/f"ck_{i:09d}.h5"
                    path.write_text(str(i))
                    print(json.dumps(dict(step=i,sha256=file_digest(path))),file=f)
            match_history(root,[2,1],history)
            with self.assertRaises(AssertionError):
                match_history(root,[3],history)
            for i in range(3):
                path = root/"ck"/f"ck_{i:09d}.h5"
                path.write_text("other")
                with self.assertRaises(AssertionError):
                    match_history(root,[2,1],history)
                path.write_text(str(i))
            origin.write_text("other")
            with self.assertRaises(AssertionError):
                match_history(root,[2,1],history)

    def test_no_intergroup_cancellation(self):
        # LW dominates. Removing it by subtraction loses both unit terms.
        cell=[dict(tr_dt=GAMMA,shell=1,group=g,cs=1.,volume=1.,mass=1.,
                   opacity=0.,energy=0.,residual=value)
              for g,value in enumerate((1.,1.e24,1.,-42.,0.),2)]
        r=energies(1.,cell)
        self.assertEqual(r["group"],3)
        self.assertEqual(r["without_lw"],2*GAMMA*(1+B))
        self.assertEqual(r["group_5"],0.)
        with self.assertRaises(AssertionError):
            energies(1.,cell[1:])

    def test_midpoint_before_full_step(self):
        def record(i,dt,erg,retry):
            return dict(step=1,attempt=i,dt_s=dt,tr_dt=GAMMA*dt,erg=erg,
                        acoustic=2.,fraction=erg/2,limit=.005,retry=retry)
        with TemporaryDirectory() as tmp:
            d=Path(tmp)
            save(d/"restart.csv",[dict(step=1,newton_rejections=0,error_rejections=1)])
            terms=[[dict(dt=4.,rtol=.005)]]
            with self.assertRaises(AssertionError):
                complete_attempts(d,1,terms)
            path=d/"midpoints.csv"
            first=record(1,8.,.02,"true")
            second=record(2,4.,.01,"false")  # equality passes
            save(path,[first,second])
            self.assertEqual(complete_attempts(d,1,terms),[2])
            for edits in (dict(fraction=.1),dict(retry="true"),dict(attempt=1),
                          dict(dt_s=3.,tr_dt=3*GAMMA),dict(limit=.05)):
                path.unlink()
                save(path,[first,{**second,**edits}])
                with self.assertRaises(AssertionError):
                    complete_attempts(d,1,terms)


if __name__=="__main__":
    unittest.main()
