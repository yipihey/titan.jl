from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cloud_prefix as prefix
import red_momentum
from refinement_cost import check_proposals, interval, interval_end, requested_target


class CloudPrefix(unittest.TestCase):
    def test_explicit_tolerance_trial(self):
        base = dict(solver=dict(dterr_rtol=.0003125,newton_tol=1e-10),nz=209)
        trial = dict(base,solver=dict(base["solver"],dterr_rtol=.00125))
        prefix.check_trial_tolerance(base,trial,.00125)
        for changed,rtol in [(base,.0003125),(trial,.0025),(dict(trial,nz=137),.00125),
                             (dict(trial,solver=dict(trial["solver"],newton_tol=1e-9)),.00125)]:
            with self.assertRaises(ValueError):
                prefix.check_trial_tolerance(base,changed,rtol)
        with self.assertRaisesRegex(ValueError,"both"):
            prefix.continuation_step(None,None,pair={},trial_rtol=.00125)

    def test_pinned_solver_sources(self):
        roots = (self.run,self.out)
        pair = {"changed":["src/kernel.jl"]}
        records = []
        for root,key in zip(roots,("parent","child")):
            folder = root/"source/src"
            folder.mkdir(parents=True)
            (folder/"kernel.jl").write_text(key)
            (root/"provenance.json").write_text(key)
            pair[key] = prefix.file_digest(root/"provenance.json")
            records.append({"files":{"src/kernel.jl":prefix.file_digest(folder/"kernel.jl")}})
        prefix.verify_solver_pair(*roots,*records,pair)
        for bad in (dict(pair,changed=[]),dict(pair,child=pair["parent"])):
            with self.assertRaises(ValueError):
                prefix.verify_solver_pair(*roots,*records,bad)
        (self.out/"source/src/kernel.jl").write_text("modified")
        with self.assertRaisesRegex(ValueError,"Changed archived"):
            prefix.verify_solver_pair(*roots,*records,pair)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.run = Path(tmp.name)
        self.out = self.run/"record"
        (self.run/"ck").mkdir()
        for name in prefix.INPUTS:
            (self.run/name).write_text("input")
        for i in range(4):
            (self.run/f"ck/ck_{i:09d}.h5").write_text(str(i))
        (self.run/"latest.toml").write_text('step=3\nsha256="wrong"\n')
        (self.run/"solver.csv").write_text(
            "step,time_s,dt_s,mode\n1,1,1,trbdf2\n2,2,1,be_fallback\n3,3,1,be\n4,")
        (self.run/"conservation.csv").write_text("step\n1\n2\n3\n4")
        (self.run/"diagnostics.csv").write_text(
            "step,time_s,dt_s\n0.0,0,1\n1.0,1,1\n2.0,2,1\n3.0,3,1\n")
        (self.run/"h2_stages.csv").write_text(
            "step,stage\n1,midpoint\n1,endpoint\n2,endpoint\n3,endpoint\n")
        def clock(path):
            i = int(path.read_text())
            return i, float(i), 1.
        mock = patch.object(prefix, "clock", clock)
        mock.start()
        self.addCleanup(mock.stop)

    def test_branch_starts_with_parent_checkpoint_then_next_solve(self):
        for name,skip in (("solver",1),("conservation",1),("diagnostics",1),("h2_stages",2)):
            path = self.run/f"{name}.csv"
            header,*rows = path.read_text().splitlines(keepends=True)
            path.write_text(header+"".join(rows[skip:]))
        (self.run/"central_h2.csv").write_text("step,stage,time_s,dt_s\n2,endpoint,2,1\n")
        files = prefix.collect(self.run,2,start=1)
        self.assertEqual(files["prefix.sha256"].count(b"ck/ck_"),2)
        self.assertNotIn(b"000000000.h5",files["prefix.sha256"])
        self.assertEqual(files["h2_stages.csv"],b"step,stage\n2,endpoint\n")
        with self.assertRaisesRegex(ValueError,"Expected solver"):
            prefix.collect(self.run,2)
        with self.assertRaisesRegex(ValueError,"outside"):
            prefix.collect(self.run,1,start=1)

    def test_momentum_parent_and_drivers(self):
        trial = self.run/"trial"
        trial.mkdir()
        parent = prefix.collect(self.run,2)["prefix.sha256"]
        (trial/"parent.sha256").write_bytes(parent)
        sha = prefix.file_digest(self.run/"provenance.json")
        control = trial/"control.toml"
        control.write_text(f'parent_provenance_sha256="{sha}"\nflux_tie_hi=0.0\n')
        for name in red_momentum.DRIVERS:
            src = Path(red_momentum.__file__).with_name(name)
            (trial/name).write_bytes(src.read_bytes())
        red_momentum.check_parent(self.run,trial,2)
        with self.assertRaisesRegex(ValueError,"pinned"):
            red_momentum.check_parent(self.run,trial,3)
        driver = trial/red_momentum.DRIVERS[0]
        driver.write_text("changed")
        with self.assertRaisesRegex(ValueError,"driver"):
            red_momentum.check_parent(self.run,trial,2)
        control.write_text(f'parent_provenance_sha256="{sha}"\nflux_tie_hi=1.0\n')
        with self.assertRaisesRegex(ValueError,"control"):
            red_momentum.check_parent(self.run,trial,2)

    def test_optional_central_budget(self):
        path = self.run/"central_h2.csv"
        header = "step,stage,time_s,dt_s\n"
        mid = "1,midpoint,1,1\n"
        rows = header+mid+"1,endpoint,1,1\n2,endpoint,2,1\n"
        path.write_text(rows+"3,")
        files = prefix.collect(self.run,2)
        self.assertEqual(files[path.name],rows.encode())
        prefix.publish(self.out,files,True)
        for bad in (rows.replace(mid,""),rows.replace(mid,"1,midpoint,1,2\n")):
            path.write_text(bad)
            with self.assertRaises(ValueError):
                prefix.collect(self.run,2)
        path.unlink()
        with self.assertRaisesRegex(ValueError,"retained central"):
            prefix.publish(self.out,prefix.collect(self.run,2),True)

    def test_optional_continuum_budget(self):
        path = self.run/"radiation_budget.csv"
        path.write_text("step,dt_s\n1,1.0\n2,1.0\n3,")
        files = prefix.collect(self.run,2)
        self.assertEqual(files[path.name],b"step,dt_s\n1,1.0\n2,1.0\n")
        prefix.publish(self.out,files,True)
        path.write_text("step,dt_s\n1,1.0\n2,1.1\n")
        with self.assertRaisesRegex(ValueError,"radiation duration"):
            prefix.collect(self.run,2)
        path.unlink()
        with self.assertRaisesRegex(ValueError,"retained radiation"):
            prefix.publish(self.out,prefix.collect(self.run,2),True)

    def test_recovery_and_incomplete_tail(self):
        first = prefix.collect(self.run, 1)
        prefix.publish(self.out, first, True)
        files = prefix.collect(self.run, 2)
        self.assertEqual(files["h2_stages.csv"].count(b"endpoint"), 2)
        self.assertTrue(files["solver.csv"].endswith(b"be_fallback\n"))
        prefix.publish(self.out, files, True)
        prefix.publish(self.out, files, False)
        with self.assertRaises(ValueError):
            prefix.publish(self.out, first, True)
        with self.assertRaisesRegex(ValueError, "digest"):
            prefix.collect(self.run, 3)
        with self.assertRaisesRegex(ValueError, "outside"):
            prefix.collect(self.run, 4)

    def test_minimum_coverage_still_verifies_later_rows(self):
        prefix.publish(self.out,prefix.collect(self.run,2),True)
        stop = prefix.recorded_stop(self.out,1)
        self.assertEqual(stop,2)
        with self.assertRaises(ValueError):
            prefix.recorded_stop(self.out,3)
        (self.out/"solver.csv").write_bytes(prefix.collect(self.run,1)["solver.csv"])
        with self.assertRaisesRegex(ValueError,"solver.csv"):
            prefix.publish(self.out,prefix.collect(self.run,stop),False)
        (self.out/"prefix.sha256").write_text("not a checkpoint\n")
        with self.assertRaises(ValueError):
            prefix.recorded_stop(self.out,1)

    def test_changed_input_prevents_partial_publication(self):
        first = prefix.collect(self.run, 1)
        prefix.publish(self.out, first, True)
        (self.run/"config.toml").write_text("changed")
        with self.assertRaisesRegex(ValueError, "prefix.sha256"):
            prefix.publish(self.out, prefix.collect(self.run, 2), True)
        prefix.publish(self.out, first, False)

    def test_different_step_and_clock(self):
        (self.run/"ck/ck_000000001.h5").write_text("2")
        with self.assertRaisesRegex(ValueError, "checkpoint clock"):
            prefix.collect(self.run, 2)
        (self.run/"ck/ck_000000001.h5").write_text("1")
        (self.run/"solver.csv").write_text("step,time_s,dt_s,mode\n1,1.0000000000000002,1,trbdf2\n")
        with self.assertRaisesRegex(ValueError, "solver clock"):
            prefix.collect(self.run, 1)

    def test_short_window(self):
        self.assertEqual(interval_end(10.,14.,None),14.)
        self.assertEqual(interval_end(10.,14.,2.),12.)
        for dt in (-1.,0.,1e-18,4.,5.,float("nan"),float("inf")):
            with self.subTest(dt=dt), self.assertRaises(ValueError):
                interval_end(10.,14.,dt)
        row = dict(bins=1,from_s=10.,target_s=12.,cap_s=2.,proposal_s=4.,
                   dt_used=2.,next_s=3.,rejected_newton=0,rejected_error=0)
        limits = dict(dt_min=.001,dt_max=10.)
        self.assertEqual(check_proposals([row],4.,3.,(0,0),limits,reference_target=12.),0)
        with self.assertRaises(ValueError):
            check_proposals([row],4.,3.,(0,0),limits)
        with self.assertRaises(ValueError):
            check_proposals([row],4.,3.,(0,0),limits,reference_target=13.)

    def test_sub_tick_checkpoint(self):
        t,dt = 1e14,0.001
        (self.run/"solver.csv").write_text(f"step,time_s,dt_s,mode,time_lo_s\n1,{t},{dt},trbdf2,{dt}\n")
        (self.run/"diagnostics.csv").write_text(f"step,time_s,dt_s,time_lo_s\n0,{t},1,0\n1,{t},{dt},{dt}\n")
        with patch.object(prefix, "clock", side_effect=[(0,t,1.,0.),(1,t,dt,dt)]):
            prefix.collect(self.run,1)
        with patch.object(prefix, "clock", side_effect=[(0,t,1.,0.),(1,t,dt,0.)]):
            with self.assertRaisesRegex(ValueError,"checkpoint clock"):
                prefix.collect(self.run,1)
        self.assertFalse(prefix.valid_advance((t,0.),(t,2*dt),dt))
        self.assertFalse(prefix.valid_advance((t,dt),(t,dt),dt))
        self.assertTrue(prefix.valid_advance((t,-dt),(t,0.),dt))

    def test_extra_steps_must_hit_each_target(self):
        def step(i,t,u,target):
            return dict(bin=i,from_s=t,time_s=u,target_s=target,dt_used=u-t,mode="trbdf2")
        steps = [step(1,10,12,12),step(2,12,13,14),step(2,13,14,14)]
        interval(steps,10,14,2)
        self.assertRaises(ValueError,interval,steps[:2],10,14,2)
        for k,v in (("dt_used",2),("target_s",13),("mode","be"),("bin",1)):
            with self.subTest(k=k), self.assertRaises(ValueError):
                interval([steps[0],dict(steps[1],**{k:v}),steps[2]],10,14,2)

    def test_proposal_chain(self):
        # Repeating the first half step at this cloud age would stop
        # one Float64 tick before the target.
        t = 136827940293633.19
        goal = 136830768262208.28
        dt = 2827968575.078125
        half = (goal-t)/2
        row = dict(bins=2,from_s=t,target_s=goal,cap_s=half,proposal_s=dt,
                   dt_used=half,next_s=half,rejected_newton=0,rejected_error=0)
        rest = dict(row,from_s=t+half,proposal_s=half)
        bounds = dict(dt_min=1e-4,dt_max=1e13)
        def check(a,b):
            return check_proposals([a,b],dt,half,(0,0),bounds)
        self.assertEqual(check(row,rest),1)
        self.assertRaises(ValueError,check,dict(row,cap_s=goal-t),rest)
        for field,value in (("dt_used",dt),("proposal_s",half),("cap_s",half/2),
                            ("rejected_error",1),("next_s",dt)):
            with self.subTest(field=field), self.assertRaises(ValueError):
                check(dict(row,**{field:value}),rest)
        self.assertRaises(ValueError,check,row,dict(rest,next_s=dt))

    def test_output_capped_reference(self):
        path = self.run/"provenance.json"
        path.write_text('{"args":["run","z19","--until","12.0"]}')
        row = dict(bins=1,from_s=10.,target_s=12.,cap_s=2.,dt_used=2.,proposal_s=4.,
                   next_s=3.,rejected_newton=0,rejected_error=0)
        args = ([row],4.,3.,(0,0),dict(dt_min=1e-4,dt_max=1e13))
        self.assertEqual(check_proposals(*args,reference_target=requested_target(self.run,12.)),0)
        self.assertRaises(ValueError,check_proposals,*args)
        self.assertRaises(ValueError,check_proposals,*args,reference_target=11.)
        self.assertRaises(ValueError,requested_target,self.run,13.)
        path.write_text('{"args":["run","z19"]}')
        self.assertRaises(ValueError,requested_target,self.run,12.)

    def test_missing_stage(self):
        (self.run/"h2_stages.csv").write_text("step,stage\n1,endpoint\n")
        with self.assertRaisesRegex(ValueError, "midpoint"):
            prefix.collect(self.run, 1)


if __name__ == "__main__":
    unittest.main()
