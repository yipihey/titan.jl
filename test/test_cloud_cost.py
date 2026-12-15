from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_cost import intervals
from compare_cloud_cost import compare


class CloudCost(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.record = Path(tmp.name)
        self.manifest = self.record/"prefix.sha256"
        self.manifest.write_text("".join("a"*64 + f"  ck/ck_{k:09d}.h5\n" for k in range(4)))
        (self.record/"diagnostics.csv").write_text(
            "step,time_s,dt_s\n0,0,1\n1,9007199254740992,9007199254740992\n"
            "2,9007199254740994,1.5\n3,9007199254740996,2\n4,")
        self.solver = self.record/"solver.csv"
        self.solver.write_text(
            "step,time_s,dt_s,wall_s,newton,gmres,rejected_newton,rejected_error,h2_transfers,h2_reuses\n"
            "1,9007199254740992,9007199254740992,100,2,2,0,0,4,0\n"
            "2,9007199254740994,1.5,6,5,40,1,2,7,2\n3,9007199254740996,2,1,3,4,0,0,3,1\n4,")

    def test_profiled_control(self):
        trial = self.record/"trial"
        trial.mkdir()
        header = ("step,warmup,dt_s,newton,gmres,rejected_newton,rejected_error,transfers,"
                  "reuses,wall_s,compile_s,gc_s,allocated_bytes,peak_rss_bytes")
        warm = "2,true,1.5,5,40,1,2,8,1,100,90,1,2000,600"
        timed = "3,false,2,3,4,0,0,3,1,1,0,0.1,200,500"
        def write(row):
            (self.record/"cost.csv").write_text(f"{header}\n{warm}\n{row}\n")
            (trial/"cost.csv").write_text(f"{header},dual_calls\n{warm},55\n{row},11\n")
        archive = self.record,self.manifest
        with patch("compare_cloud_cost.pinned_provenance") as pinned, patch("subprocess.run") as diff:
            write(timed)
            a,b = compare(self.record,trial,archive)
            self.assertEqual((a["dual_calls"],b["dual_calls"],b["wall_s"]),(None,11,1.0))
            pinned.assert_called_once_with(*archive,range(1,4))
            self.assertEqual(diff.call_count,2)
            diff.assert_called_with(["h5diff","-q",self.record/"ck/ck_000000003.h5",
                                     trial/"trial-3.h5"],check=True)
            for col in (2,3,4,5,6,7,8):
                data = timed.split(",")
                data[col] = "9"
                write(",".join(data))
                with self.assertRaisesRegex(ValueError,"ledger"):
                    list(compare(self.record,trial,archive))

    def test_half_open_windows_and_subtick_duration(self):
        first, last = intervals(self.record, [0, 1, 3])
        self.assertEqual(first["wall_s"], 100)
        self.assertEqual(last, dict(from_step=1, to_step=3, accepted=2, duration_s=3.5,
            clock_increment_s=4, min_dt_s=1.5, max_dt_s=2, wall_s=7, simulated_s_per_wall_s=0.5,
            retried_steps=1, wall_s_on_retried_steps=6, accepted_newton=8, gmres=44,
            rejected_newton=1, rejected_error=2, h2_transfers=10, h2_reuses=3))

    def test_continuation_excludes_parent_work(self):
        expected = list(intervals(self.record,[1,2,3]))
        pins = self.manifest.read_text().splitlines(keepends=True)
        self.manifest.write_text("".join(pins[1:]))
        for path in (self.solver,self.record/"diagnostics.csv"):
            header,_,*rest = path.read_text().splitlines(keepends=True)
            path.write_text(header+"".join(rest))
        self.assertEqual(list(intervals(self.record,[1,2,3])),expected)
        with self.assertRaisesRegex(ValueError,"First recorded"):
            list(intervals(self.record,[0,3]))
        self.manifest.write_text(pins[1]+pins[3])
        with self.assertRaisesRegex(ValueError,"consecutive"):
            list(intervals(self.record,[1,3]))

    def test_bounds(self):
        for edges in ([], [1], [-1, 2], [1, 1], [1, 3, 2], [0, 4]):
            with self.subTest(edges=edges), self.assertRaises(ValueError):
                list(intervals(self.record, edges))

    def test_same_epoch_and_compensated_carry(self):
        header = self.solver.read_text().splitlines()[0] + ",time_lo_s\n"
        unit = ",1,2,2,0,0,3,0,"
        t = 1.e14
        # The first advance stays in the same Float64 bin. The second
        # crosses the midpoint with a negative remaining correction.
        self.solver.write_text(header +
            f"1,{t},0.00390625{unit}0.00390625\n"
            f"2,{t+0.015625},0.0078125{unit}-0.00390625\n")
        (self.record/"diagnostics.csv").write_text(
            "step,time_s,dt_s,time_lo_s\n" +
            f"0,{t},1,0\n1,{t},0.00390625,0.00390625\n"
            f"2,{t+0.015625},0.0078125,-0.00390625\n")
        for row in intervals(self.record,[0,1,2]):
            self.assertEqual(row["duration_s"],row["clock_increment_s"])
        self.solver.write_text(self.solver.read_text().replace(",-0.00390625",",0"))
        with self.assertRaises(ValueError):
            list(intervals(self.record,[0,2]))

    def test_inconsistent_history(self):
        original = self.solver.read_text()
        for bad in ("1.25,6,5", "1,6,5", "1.5,nan,5", "1.5,0,5", "1.5,6,-1"):
            self.solver.write_text(original.replace("1.5,6,5", bad))
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                list(intervals(self.record, [1, 3]))
