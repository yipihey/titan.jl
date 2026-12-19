"""Reject false explorer handoffs and test conservation across a solver revision."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from cloud_lineage import append_profiles, concatenate, join, file_digest, check_performance
from explorer.serve import join_steps


class LineageTest(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.export = self.root/"export"
        self.export.mkdir()
        self.meta = dict(frames=[])
        self.raw = bytearray()

    def append(self,start,blocks,**changes):
        rows = [{"step":str(i),"nz":"1"} for i in range(start,start+2)]
        frames = [dict(s=[start+i],n=1,off=4*i) for i in range(2)]
        source = dict(scalars=["step"],fields=[["T","K"]],frames=frames)
        source.update(changes)
        (self.export/"frames.json").write_text(json.dumps(source))
        (self.export/"frames.f32").write_bytes(blocks)
        append_profiles(self.meta,self.raw,self.root,rows)

    def test_match_once_and_rebase(self):
        self.append(0,b"11112222")
        self.append(1,b"22223333")
        self.assertEqual(self.raw,b"111122223333")
        self.assertEqual([r["off"] for r in self.meta["frames"]],[0,4,8])

    def test_fail_closed(self):
        self.append(0,b"11112222")
        for start,data,kwargs in ((1,b"22203333",{}),(2,b"22223333",{}),
                                 (1,b"22223333",dict(fields=[["T","eV"]])),
                                 (1,b"2222333",{})):
            with self.subTest(start=start,data=data), self.assertRaises(ValueError):
                self.append(start,data,**kwargs)

    def test_integrate_across_branch(self):
        self.append(0,b"11112222")
        self.append(1,b"22223333")
        path = self.root/"conservation.csv"
        header = b"step,imbalance,h2_escaped_erg,h2_held_erg\n"
        concatenate(path,header+b"1,4,3,1\n")
        concatenate(path,header+b"2,-2,-5,2\n")
        join_steps(self.meta,path,("imbalance",))
        self.assertEqual(self.meta["frames"][-1]["s"][-3:],[2,8,0.25])
        with self.assertRaisesRegex(ValueError,"columns"):
            concatenate(path,b"step,x\n3,1\n")

    def test_wrong_parent_or_changed_inputs(self):
        pin = self.root/"parent"
        pin.mkdir()
        (self.root/"provenance.json").write_text("{}")
        info = dict(args=["branch"],parent_provenance_sha256="bad",parent={"step":1})
        with self.assertRaisesRegex(ValueError,"Unrelated"):
            join(self.root,self.root,info,None)
        info["parent_provenance_sha256"] = file_digest(self.root/"provenance.json")
        (pin/"latest.toml").write_text("step = 2")
        with self.assertRaisesRegex(ValueError,"pointer"):
            join(self.root,self.root,info,None)

    def test_performance_uses_both_clock_words_and_solver_work(self):
        point = dict(t_s="1e16",time_lo_s="0.125",mode="trbdf2",dt_s="2",
                     newton_iters="7",err_est="0.25",rej_newton="0",rej_err="1")
        sample = dict(time_s="1e16",time_lo_s="0.125")
        solver = dict(dt_s="2",mode="trbdf2",newton="7",error_estimate="0.25",
                      rejected_newton="0",rejected_error="1")
        check_performance(point,sample,solver)
        for key in ("time_lo_s","newton_iters","rej_err","mode"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_performance(dict(point,**{key:"0"}),sample,solver)
