from pathlib import Path
import json
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cloud_prefix as prefix
from cloud_slice import archive
import red_momentum
from check_cloud_convection import check_step
from refinement_cost import check_proposals, check_reference, interval, interval_end, requested_target


class CloudPrefix(unittest.TestCase):
    def test_convective_substep_below_clock_spacing(self):
        # The same high clock before and after a substep can still
        # represent a positive elapsed time at a late cloud age.
        dt = 2.0**-10
        t = 2.0**47
        row = dict(dt_used=dt,tr_flux=0.,end_flux=0.,tr_power=0.,
                   end_power=0.,convective_heat_erg=0.)
        clock = dict(from_s=t,time_s=t,from_lo_s=dt,time_lo_s=2*dt)
        self.assertEqual(check_step(row,1.,clock),0.)
        for bad in (dict(clock,time_lo_s=dt),dict(clock,time_lo_s=3*dt),
                    dict(from_s=t,time_s=t,from_lo_s=dt)):
            with self.assertRaises(ValueError):
                check_step(row,1.,bad)
        self.assertEqual(check_step(row,1.,dict(from_s=1.,time_s=1.+dt)),0.)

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

    def test_archive_contiguous_subset(self):
        export = self.run/"export"
        export.mkdir()
        meta = dict(fields=[["rho","density"]],scalars=["step","time_s","time_lo_s"],
                    frames=[dict(n=1,off=4*i,s=[i,i,0]) for i in range(4)])
        (export/"frames.json").write_text(json.dumps(meta))
        (export/"frames.f32").write_bytes(bytes(range(16)))
        (export/"perf.csv").write_text("step,t_s\n1,1\n2,2\n3,3\n4,")
        with self.assertRaises(ValueError):
            archive(self.run,1,2,self.out)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/"interval"
            archive(self.run,1,2,out)
            self.assertEqual(prefix.recorded_span(out/"pin",1),(1,2))
            self.assertEqual((out/"pin/h2_stages.csv").read_text(),"step,stage\n2,endpoint\n")
            self.assertEqual((out/"export/frames.f32").read_bytes(),bytes(range(4,12)))
            index = json.loads((out/"export/frames.json").read_text())
            self.assertEqual([f["off"] for f in index["frames"]],[0,4])
            self.assertFalse((out/"latest.toml").exists())
            with self.assertRaises(ValueError):
                archive(self.run,1,2,out)
            for error in ("clock","offset","truncated"):
                bad = Path(tmp)/error
                frames = meta["frames"]
                frames[2]["s"][2] = 1e-30 if error=="clock" else 0
                frames[2]["off"] = 7 if error=="offset" else 8
                (export/"frames.json").write_text(json.dumps(meta))
                if error=="truncated":
                    (export/"frames.f32").write_bytes(bytes(range(11)))
                with self.assertRaises(ValueError):
                    archive(self.run,1,2,bad)
                self.assertFalse(bad.exists())

    def test_midpoints_include_retries_and_allow_backward_euler(self):
        path = self.run/"radiation_midpoints.csv"
        header = "step,check,dt_s,fraction,limit,retry\n"
        retry = "1,1,2,0.006,0.005,true\n"
        passed = "1,2,1,0.005,0.005,false\n"
        path.write_text(header+retry+passed+"2,1,")
        files = prefix.collect(self.run,2)
        self.assertEqual(files[path.name],(header+retry+passed).encode())
        prefix.publish(self.out,files,True)
        for end in ("",passed.replace("false","true"),passed.replace("1,2,1","1,2,2"),
                    passed.replace("1,2,1","1,3,1")):
            path.write_text(header+retry+end)
            with self.assertRaises(ValueError):
                prefix.collect(self.run,2)
        path.unlink()
        with self.assertRaises(ValueError):
            prefix.publish(self.out,prefix.collect(self.run,2),True)

    def test_midpoint_energy_and_clock(self):
        path = self.run/"radiation_midpoints.csv"
        header = "step,check,dt_s,tr_dt,shell,group,erg,acoustic,fraction,limit,retry\n"
        retry = "1,1,2,1.1715728752538097,15,4,Inf,0,Inf,0.005,true\n"
        passed = "1,2,1,0.5857864376269049,15,4,1,200,0.005,0.005,false\n"
        path.write_text(header+retry+passed)
        self.assertEqual(prefix.collect(self.run,2)[path.name],path.read_bytes())
        for old,new in (("0.5857864376269049","0.5"),("1,200","1,201"),
                        ("15,4","15,1"),("1,200","-1,200"),("1,200","1,NaN")):
            path.write_text(header+retry+passed.replace(old,new))
            with self.assertRaisesRegex(ValueError,"radiation midpoint"):
                prefix.collect(self.run,2)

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

    def test_backward_euler_reference(self):
        saved = dict(mode="be_fallback",newton=7,gmres=55,rejected_newton=2,rejected_error=0)
        ledger = dict(dE_tot=-10.,flux_work=11.,src_net=1.,imbalance=0.,h2_escaped_erg=4.)
        row = dict(saved,**ledger)
        row["niters"] = row.pop("newton")
        row["escaped_erg"] = row.pop("h2_escaped_erg")
        check_reference(row,saved,ledger)
        for key in row:
            wrong = "trbdf2" if key=="mode" else row[key]+1
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_reference(dict(row,**{key:wrong}),saved,ledger)

    def test_extra_steps_must_hit_each_target(self):
        def step(i,t,u,target):
            return dict(bin=i,from_s=t,time_s=u,target_s=target,dt_used=u-t,mode="trbdf2")
        steps = [step(1,10,12,12),step(2,12,13,14),step(2,13,14,14)]
        interval(steps,10,14,2)
        mixed = [dict(steps[0],mode="be_fallback"),dict(steps[1],mode="be"),steps[2]]
        interval(mixed,10,14,2,allow_be=True)
        with self.assertRaises(ValueError):
            interval(mixed,10,14,2)
        with self.assertRaises(ValueError):
            interval([*mixed[:2],dict(steps[2],mode="unknown")],10,14,2,allow_be=True)
        self.assertRaises(ValueError,interval,steps[:2],10,14,2)
        for k,v in (("dt_used",2),("target_s",13),("mode","be"),("bin",1)):
            with self.subTest(k=k), self.assertRaises(ValueError):
                interval([steps[0],dict(steps[1],**{k:v}),steps[2]],10,14,2)

    def test_free_refinement_needs_two_representable_steps(self):
        # Step 160 last quarter. One rounded subtraction overshoots by
        # 2^-28 seconds even though the leading clock words match.
        start = (1.374158494203107e14,0.005987662822008133)
        goal = (1.374158830897316e14,0.0005992650985717773)
        dt = 3.3669420885236606e7
        self.assertEqual(prefix.clock_after(start,dt),(goal[0],goal[1]+2.**-28))
        def row(start,cap):
            end = prefix.clock_after(start,cap)
            return dict(bins=4,from_s=start[0],from_lo_s=start[1],target_s=goal[0],
                        time_s=end[0],time_lo_s=end[1],
                        target_lo_s=goal[1],proposal_s=dt,cap_s=cap,dt_used=cap,
                        next_s=dt,rejected_newton=0,rejected_error=0)
        mid = prefix.clock_after(start,dt/2)
        end_dt = 1.68347104426183e7
        self.assertEqual(prefix.clock_after(mid,end_dt),goal)
        rows = [row(start,dt/2),row(mid,end_dt)]
        args = (dt,dt,(0,0),dict(dt_min=1e-4,dt_max=dt))
        self.assertEqual(check_proposals(rows,*args,free=True),1)
        self.assertRaises(ValueError,check_proposals,[row(start,dt)],*args,free=True)
        self.assertRaises(ValueError,check_proposals,rows,*args)

    def test_one_ulp_short_proposal_cannot_leave_a_subminimum_interval(self):
        start = (1.3741890106815038e14,0.0032348311628993542)
        dt = 1114.2498386225475
        proposal = 1114.2498386225473
        goal = prefix.clock_after(start,dt)
        row = dict(bins=4,from_s=start[0],from_lo_s=start[1],target_s=goal[0],
                   target_lo_s=goal[1],proposal_s=proposal,cap_s=dt/2,dt_used=dt/2,
                   time_lo_s=prefix.clock_after(start,dt/2)[1],next_s=proposal,
                   rejected_newton=0,rejected_error=0)
        args = proposal,proposal,(0,0),dict(dt_min=1e-4,dt_max=dt)
        self.assertEqual(check_proposals([row],*args,free=True),1)
        self.assertRaises(ValueError,check_proposals,[dict(row,cap_s=dt)],*args,free=True)

    def test_refinement_resolves_subtick_duration(self):
        t = 1.e14
        dt = 2.**-9
        # Both intermediate and final clocks stay in the same Float64 bin.
        def sub(i):
            return dict(bins=2,bin=i,from_s=t,time_s=t,target_s=t,
                        from_lo_s=(i-1)*dt,time_lo_s=i*dt,target_lo_s=i*dt,
                        dt_used=dt,mode="trbdf2",proposal_s=4*dt,cap_s=dt,next_s=4*dt,
                        rejected_newton=0,rejected_error=0)
        def check(steps):
            interval(steps,t,t,2,tails=(0.,2*dt),free_dt=2*dt)
        steps = [sub(1),sub(2)]
        check(steps)
        for field in ("time_lo_s","from_lo_s","target_lo_s","dt_used"):
            with self.subTest(field=field),self.assertRaises(ValueError):
                check([steps[0],dict(steps[1],**{field:0.})])
        bounds = dict(dt_min=1e-4,dt_max=1e13)
        self.assertEqual(check_proposals(steps,4*dt,4*dt,(0,0),bounds),0)
        with self.assertRaisesRegex(ValueError,"cap"):
            check_proposals([dict(steps[0],cap_s=0.)],4*dt,4*dt,(0,0),bounds)

    def test_only_requested_outputs_round_the_clock(self):
        # A unit step from a nonzero low component has an exactly
        # representable high part but retains the low component when free.
        lo = 2.**-54
        step = dict(bin=1,from_s=10.,time_s=11.,target_s=11.,from_lo_s=lo,
                    time_lo_s=0.,target_lo_s=0.,dt_used=1.,mode="trbdf2")
        interval([step],10.,11.,1,tails=(lo,0.))
        with self.assertRaises(ValueError):
            interval([step],10.,11.,1,tails=(lo,0.),free_dt=1.)
        interval([dict(step,time_lo_s=lo,target_lo_s=lo)],10.,11.,1,tails=(lo,lo),free_dt=1.)

    def test_capped_pressure_trial(self):
        # Advance by a fraction of a tick. The high part cannot see the cap.
        dt = 2.**-55
        row = dict(bins=1,from_s=1.,target_s=1.,from_lo_s=0.,time_lo_s=dt,
                   target_lo_s=dt,cap_s=dt,proposal_s=2*dt,dt_used=dt,
                   next_s=dt,rejected_newton=0,rejected_error=0)
        def check(r,**kwargs):
            return check_proposals([r],2*dt,dt,(0,0),dict(dt_min=dt/2,dt_max=1.),
                                   free=True,**kwargs)
        self.assertEqual(check(row,capped_trial=True),0)
        with self.assertRaises(ValueError):
            check(row)
        with self.assertRaises(ValueError):
            check(dict(row,cap_s=float("inf")),capped_trial=True)
        with self.assertRaises(ValueError):
            check(row,capped_trial=True,reference_target=1.)
        del row["target_lo_s"]
        with self.assertRaises(ValueError):
            check(row,capped_trial=True)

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
