"""Restart checks across older and newer cloud ledger sets."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_cloud_resume import compare_ledgers, compare_work, initial_recipe, reference_origin, table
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

    def test_fresh_recipe(self):
        args = ["run","z19","--nz","101","--out","a","--steps","4","--cia"]
        recipe = initial_recipe(args)
        self.assertEqual(recipe, ["run","z19","--nz","101","--cia"])
        split = args[:5]+["b","--steps","2","--cia"]
        self.assertEqual(recipe, initial_recipe(split))
        for different in (split[:-1],split+["--compensated-exchange"],split[:3]+["202"]+split[4:]):
            self.assertNotEqual(recipe, initial_recipe(different))
        for bad in (args+["--steps","1"],args[:-2],args[:4]+args[6:],["branch"]+args[1:]):
            with self.assertRaises(ValueError):
                initial_recipe(bad)

    def test_reference_origin(self):
        direct=dict(args=["run","z19","--wall","100"],git="v1",files={},patch_sha256="x",
                    threads=1,julia="1.12")
        reference_origin(direct,dict(direct,args=["run","z19","--wall","200"]))
        for edit in (dict(git="v2"),dict(parent={}),dict(args=["branch","z19"]),
                     dict(args=["run","eulerian"]),dict(threads=2),dict(files={"a":"z"})):
            with self.subTest(edit=edit),self.assertRaises(ValueError):
                reference_origin(direct,dict(direct,**edit))
        branch=dict(direct,args=["branch","path"],parent={"step":12},parent_provenance_sha256="y")
        reference_origin(branch,dict(branch,git="v2"))
        with self.assertRaises(ValueError):
            reference_origin(branch,dict(branch,parent={"step":13}))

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

    def test_across_revisions_only_wall_time_may_change(self):
        a,b = [root/"solver.csv" for root in (self.full,self.split)]
        header = "step,wall_s,gmres,h2_transfers,h2_reuses\n"
        a.write_text(header+"7,9.5,95,5,1\n8,8,60,5,1\n")
        b.write_text(header+"7,6,95,5,1\n")
        compare_work(a,b,[7])
        for row in ("7,6,94,5,1","7,6,95,6,0","7,nan,95,5,1","8,6,95,5,1",""):
            with self.subTest(row=row),self.assertRaises(ValueError):
                b.write_text(header+row+"\n")
                compare_work(a,b,[7])
        b.write_bytes(a.read_bytes())
        with self.assertRaisesRegex(ValueError,"Extra work"):
            compare_work(a,b,[7])


if __name__=="__main__":
    unittest.main()
