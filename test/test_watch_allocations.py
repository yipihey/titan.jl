"""The observer must never attach current measurements to the wrong step."""
import csv
from pathlib import Path
import runpy
import tempfile
import unittest

watcher = runpy.run_path(str(Path(__file__).resolve().parents[1]/"scripts/watch_allocations.py"))


class AllocationHistory(unittest.TestCase):
    def test_finished(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)/"run"
            root.mkdir()
            (root/"provenance.json").write_text("{}")
            (root/"solver.csv").write_text(
                "step,wall_s,time_s,time_lo_s,dt_s,newton,gmres\n1,1.2,10,0,4,3,5\n")
            status = dict(step=1,wall_s=1.2,time_s=10,time_lo_s=0,dt_s=4,newton=3,gmres=5,
                          step_allocated_bytes=1024,step_gc_s=0.1,process_peak_rss_bytes=999)
            (root/"status.toml").write_text('state="wall_budget"\n' +
                "".join(f"{k}={v}\n" for k,v in status.items()))
            out = Path(tmp)/"metrics.csv"
            watch = watcher["watch"]
            watch(root,out,1)
            with out.open() as stream:
                row, = csv.DictReader(stream)
            self.assertEqual(row["step_allocated_bytes"],"1024")
            with self.assertRaises(FileExistsError):
                watch(root,out,1)
            with self.assertRaises(ValueError):
                watch(root,root/"other.csv",1)
            sample = watcher["sample"]
            self.assertIsNone(sample(root,dict(status,state="failed")))
            for bad in (dict(time_lo_s=1e-18), dict(step_gc_s=-1), dict(step_gc_s=float("nan"))):
                with self.assertRaises(ValueError):
                    sample(root,dict(status,state="running",**bad))
            original = out.read_bytes()
            watch(root,out,1,append=True)
            self.assertEqual(out.read_bytes(),original)
            with (root/"solver.csv").open("a") as ledger:
                ledger.write("2,1.2,14,0,4,3,5\n")
            status.update(step=2,time_s=14)
            (root/"status.toml").write_text('state="step_budget"\n' +
                "".join(f"{k}={v}\n" for k,v in status.items()))
            watch(root,out,1,append=True)
            extended = out.read_bytes()
            self.assertTrue(extended.startswith(original))
            with out.open() as stream:
                self.assertEqual([r["step"] for r in csv.DictReader(stream)],["1","2"])
            for bad in (extended.rstrip(),extended.replace(b"1.2,",b"1.1,"),
                        extended+extended.splitlines(keepends=True)[-1]):
                out.write_bytes(bad)
                with self.assertRaises(ValueError):
                    watch(root,out,1,append=True)
                self.assertEqual(out.read_bytes(),bad)
            out.write_bytes(extended)
            (root/"provenance.json").write_text("changed")
            with self.assertRaises(ValueError):
                watch(root,out,1,append=True)
