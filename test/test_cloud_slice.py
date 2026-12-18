"""Check sparse binary extraction including gaps in requested step numbers."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from cloud_slice import copy_checkpoints, select_frames


class CheckpointCopies(unittest.TestCase):
    def test_sparse_and_independent(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            source=root/"ck"
            source.mkdir()
            for i in range(514):
                (source/f"ck_{i:09d}.h5").write_text(str(i))
            last="ck_000000513.h5"
            (source/last).chmod(0o400)
            for mode in ("native","portable"):
                out=root/mode
                out.mkdir()
                steps=[0,*range(2,514)]
                if mode=="portable":
                    with patch("cloud_slice.sys.platform","other"):
                        copy_checkpoints(root,out,steps)
                else:
                    copy_checkpoints(root,out,steps)
                copies=out/"ck"
                self.assertEqual(sorted(int(p.read_text()) for p in copies.iterdir()),steps)
                self.assertFalse((copies/last).samefile(source/last))
                (copies/last).write_text("edited")
                self.assertEqual((source/last).read_text(),"513")
                self.assertEqual((source/last).stat().st_mode & 0o777,0o400)
                with self.assertRaises(FileExistsError):
                    copy_checkpoints(root,out,steps)


class Selection(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.data=bytes(range(16))
        (self.root/"frames.f32").write_bytes(self.data)
        self.clocks={i:(1.e16,i/8) for i in range(4)}
        self.frames=[dict(s=[i,*self.clocks[i]],off=4*i,n=1) for i in range(4)]

    def extract(self,steps):
        index=dict(scalars=["step","time_s","time_lo_s"],fields=[["field","unit"]],frames=self.frames)
        (self.root/"frames.json").write_text(json.dumps(index))
        out=self.root/"out"
        select_frames(self.root,out,steps,self.clocks)
        return json.loads((out/"frames.json").read_text())["frames"],(out/"frames.f32").read_bytes()

    def test_sparse(self):
        frames,data=self.extract([0,2,3])
        self.assertEqual([f["off"] for f in frames],[0,4,8])
        self.assertEqual(data,self.data[:4]+self.data[8:])

    def test_invalid_steps(self):
        for steps in ([],[1,1],[2,0],[-1,1],[0,4]):
            with self.assertRaises(ValueError):
                self.extract(steps)

    def test_overlap(self):
        self.frames[2]["off"]=3
        with self.assertRaisesRegex(ValueError,"Overlapping"):
            self.extract([0,2])

    def test_gap(self):
        self.frames[1]["off"]=5
        with self.assertRaisesRegex(ValueError,"Noncontiguous"):
            self.extract([0,1])

    def test_low_clock(self):
        self.clocks[2]=(1.e16,0)
        with self.assertRaisesRegex(ValueError,"clocks"):
            self.extract([0,2])


if __name__=="__main__":
    unittest.main()
