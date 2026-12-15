"""Check replay accounting on archived retries and predicted H₂ fields.

Usage: python3 -B test/check_cloud_retry_cost.py RUN PIN TRACE ANCHOR
"""
import csv
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_retry_cost import audit, failure_rows, schedule, linear_summary


class RetryTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.folder = Path(scratch.name)
        for name in ("linear","solves","closure","transfer","trials","cauchy","iterations"):
            shutil.copyfile(source/(name+".csv"),self.folder/(name+".csv"))

    def check(self):
        return audit(root,pin,self.folder,anchor)

    def change(self,name,index,key,value):
        path = self.folder/(name+".csv")
        with path.open() as f:
            rows = list(csv.DictReader(f))
        rows[index][key] = value
        with path.open("w") as f:
            writer = csv.DictWriter(f,fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    def test_measured_retry(self):
        rows = self.check()
        if anchor==190:
            self.assertTrue(all(r["success"] and r["accepted"] for r in rows))
            self.assertEqual([r["last"]-r["first"]+1 for r in rows],[2,4,4,4])
            return
        if anchor==174:
            self.assertEqual([r["stage"] for r in rows if r["accepted"]],["be_endpoint"]*2)
            failed = [r for r in rows if not r["success"]]
            self.assertEqual([r["attempt"] for r in failed],[1,2,3])
            self.assertEqual(failed[-1]["dt_s"],rows[-2]["dt_s"])
        else:
            self.assertEqual([r["stage"] for r in rows if r["accepted"]],
                             ["midpoint","endpoint"]*2)
        self.assertTrue(any(not r["success"] and not r["accepted"] and r["gmres"]>0 for r in rows))
        failures = list(failure_rows(self.folder,rows))
        self.assertEqual(len(failures),sum(not r["success"] for r in rows))
        self.assertTrue(all(r["linear"]>0 and r["finite"]>0 for r in failures))
        self.assertTrue(all(r["trials"]==r["finite"] for r in failures))

    def test_wrong_clock(self):
        self.change("solves",-1,"stage_dt",0)
        with self.assertRaisesRegex(ValueError,"clock"):
            self.check()

    def test_prediction_accounting(self):
        if anchor!=190:
            self.skipTest("Requires Run 63's first predicted field")
        for offset,value in ((0,"true"),(-2,"false"),(-1,"true")):
            with self.subTest(offset=offset):
                self.change("solves",offset,"predicted",value)
                with self.assertRaisesRegex(ValueError,"prediction|closure"):
                    self.check()
                self.change("solves",offset,"predicted","true" if offset==-2 else "false")

    def test_same_duration_fallback(self):
        ref = dict(rejected_newton=2,rejected_error=0,mode="be_fallback",dt_s=2.)
        self.assertEqual([(i,t,ok) for i,t,ok,_ in schedule(ref)],
                         [(1,8.,False),(2,4.,False),(3,2.,False),(3,2.,True)])
        for bad in (dict(rejected_newton=1),dict(rejected_newton=3),dict(rejected_error=1)):
            with self.assertRaises(ValueError):
                list(schedule(ref | bad))

    def test_wrong_closure(self):
        self.change("closure",-1,"relative",0.5)
        with self.assertRaisesRegex(ValueError,"closure"):
            self.check()

    def test_wrong_linear_work(self):
        self.change("linear",-1,"gmres_total",-1)
        with self.assertRaisesRegex(ValueError,"linear"):
            self.check()

    def test_cap_is_not_failure(self):
        item = dict(iters="40",kind="initial",reuse="false",ok="true",
                    relres="1e-5",target="1e-5",met="true")
        result = linear_summary([item,item|dict(kind="augmented",met="false",relres="2e-5"),
                                 item|dict(kind="fallback",reuse="true",iters="12")],40)
        self.assertEqual(result,dict(initial=1,augmented=1,fallback=1,reused_band=1,
                                     at_cap=2,met_at_cap=1,invalid=0,max_ratio=2.))

    def test_invalid_linear_residual(self):
        self.change("linear",0,"relres",-1)
        with self.assertRaisesRegex(ValueError,"linear residual"):
            self.check()

    def test_linear_detail(self):
        for r in audit(root,pin,self.folder,anchor,detail=True):
            self.assertEqual(r["linear"],r["initial"]+r["augmented"]+r["fallback"])
            self.assertLessEqual(r["at_cap"]-r["met_at_cap"],r["missed"])

    def test_nonfinite_closure(self):
        self.change("closure",0,"thermal","NaN")
        with self.assertRaisesRegex(ValueError,"closure"):
            self.check()

    def test_wrong_transfer(self):
        self.change("transfer",-1,"iteration",0)
        with self.assertRaisesRegex(ValueError,"transfer"):
            self.check()


if __name__=="__main__":
    root,pin,folder = map(Path,sys.argv[1:4])
    anchor = int(sys.argv[4])
    source = folder/str(anchor)
    unittest.main(argv=sys.argv[:1])
