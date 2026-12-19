"""Restart checks across older and newer cloud ledger sets."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_cloud_resume import compare_ledgers, table
from cloud_prefix import curvature


class LedgerTest(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.full,self.split = (Path(directory.name)/name for name in ("full","split"))
        self.common = {"solver.csv","conservation.csv","diagnostics.csv","h2_stages.csv",
                       "radiation_budget.csv","radiation_midpoints.csv"}
        for root in (self.full,self.split):
            root.mkdir()
            for name in self.common:
                (root/name).write_text("step\n1\n")
        self.current = self.common | {"step_errors.csv"}

    def compare(self,a,b):
        compare_ledgers(self.full,self.split,a,b)

    def test_location_matters_even_with_identical_score(self):
        for root,k in ((self.full,58),(self.split,59)):
            path = root/"step_errors.csv"
            path.write_text("step,check,dt_s,rtol,limit,accepted,family,k,component,value,weight,scale,before,mid,after\n"
                            f"1,1,1,0.01,1.2,true,E,{k},2,0,1,0.1,1,1,1\n")
            row, = table(path)
            curvature(row)
        with self.assertRaisesRegex(ValueError,"Different step_errors.csv"):
            self.compare(self.current,self.current)
        (self.split/"step_errors.csv").write_bytes((self.full/"step_errors.csv").read_bytes())
        self.compare(self.current,self.current)

    def test_history_sets(self):
        self.compare(self.common,self.common)
        with self.assertRaisesRegex(ValueError,"Different ledgers"):
            self.compare(self.common,self.current)
        missing = self.common - {"radiation_midpoints.csv"}
        with self.assertRaisesRegex(ValueError,"Missing ledgers"):
            self.compare(missing,missing)


if __name__=="__main__":
    unittest.main()
