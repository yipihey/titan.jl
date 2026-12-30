"""Fast process and lineage tests. Solver continuation lives in test_experiment.jl."""

import importlib.machinery
import io
import json
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

path = Path(__file__).resolve().parents[1] / "bin/titan"
cli = types.ModuleType("titan")
cli.__file__ = str(path)
importlib.machinery.SourceFileLoader("titan", str(path)).exec_module(cli)


class Supervisor(unittest.TestCase):
    def test_comparison_forwards_optional_spectrum_path(self):
        for tail in ([], ["--h2-tables", "molecular data", "--existing-cache"]):
            argv = ["titan", "compare", "left", "right", *tail]
            with patch.object(sys, "argv", argv), patch.object(cli, "julia") as launch:
                cli.main()
            launch.assert_called_once_with(
                *(["--compiled-modules=existing"] if tail else []),
                cli.ROOT / "scripts/compare.jl", Path("left"), Path("right"),
                *([Path("molecular data")] if tail else []))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def test_existing_cache_only_changes_julia_startup(self):
        out = self.root / "check"
        argv = ["titan", "run", "eulerian", "--out", str(out), "--existing-cache"]
        meta = {"files": {}, "git": "test", "args": argv[1:]}

        def worker(flag, script, action, directory, problem, *args):
            self.assertEqual(flag, "--compiled-modules=existing")
            self.assertEqual(script, cli.ROOT / "scripts/experiment.jl")
            self.assertEqual((action, directory, problem), ("run", out, "eulerian"))
            self.assertNotIn(flag, args)
            (out / "status.toml").write_text('step=1\nstate="target"\n')

        with (
            patch.object(sys, "argv", argv),
            patch.object(cli, "provenance", return_value=(meta, b"")),
            patch.object(cli, "julia", worker),
            patch.object(sys, "stdout", io.StringIO()),
        ):
            cli.main()
        self.assertIn("--existing-cache", json.loads((out / "events.jsonl").read_text())["args"])

    def test_balanced_isotopes_requires_advection_and_records_the_flag(self):
        out = self.root / "isotopes"
        argv = ["titan","run","abn02","--balanced-isotopes","--out",str(out)]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"Lagrangian"):
            cli.main()
        self.assertFalse(out.exists())
        argv[2] = "z19"
        def worker(script,*args):
            self.assertEqual(args[-1],"--balanced-isotopes")
            (out / "status.toml").write_text('step=1\nstate="target"\n')
        meta = {"files": {}, "git":"test", "args":argv[1:]}
        with (
            patch.object(sys,"argv",argv),
            patch.object(cli,"provenance",return_value=(meta,b"")),
            patch.object(cli,"julia",worker),
            patch.object(sys,"stdout",io.StringIO()),
        ):
            cli.main()
        self.assertIn("--balanced-isotopes",json.loads((out / "events.jsonl").read_text())["args"])

    def test_compensated_storage_needs_fixed_grid_and_existing_branch_rays(self):
        out = self.root / "child"
        for flag in ("--compensated-exchange","--compensated-density"):
            argv = ["titan","run","abn02","--out",str(out),flag]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"fixed"):
                cli.main()
        (self.root / "latest.toml").write_text("step=1\n")
        (self.root / "config.toml").write_text('[mesh]\nmode="eulerian"\n[radiation]\n')
        argv = ["titan","branch",str(self.root),"--out",str(out),"--compensated-exchange"]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"transient IR"):
            cli.main()
        self.assertFalse(out.exists())

    def test_angular_refinement_requires_fixed_cloud(self):
        out = self.root / "rings"
        argv = ["titan","run","abn02","--out",str(out),"--ir-rings","2"]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"fixed"):
            cli.main()
        argv[2], argv[-1] = "eulerian", "0"
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"positive"):
            cli.main()
        self.assertFalse(out.exists())
        argv[-1:] = ["2","--balanced-isotopes","--compensated-exchange","--compensated-density"]
        def worker(script,*args):
            self.assertEqual(args[-4:],("--ir-rings=2","--balanced-isotopes",
                                       "--compensated-exchange","--compensated-density"))
            (out / "status.toml").write_text('step=1\nstate="target"\n')
        with (
            patch.object(sys,"argv",argv),
            patch.object(cli,"provenance",return_value=({"files":{},"git":"test","args":argv[1:]},b"")),
            patch.object(cli,"julia",worker),
            patch.object(sys,"stdout",io.StringIO()),
        ):
            cli.main()

    def test_lw_preconditioner_is_a_fixed_cloud_option(self):
        out = self.root / "cloud"
        argv = ["titan", "run", "abn02", "--precond-lw", "--out", str(out)]
        with patch.object(sys, "argv", argv), self.assertRaisesRegex(ValueError, "fixed"):
            cli.main()
        self.assertFalse(out.exists())
        argv[2] = "z19"
        def worker(script,*args):
            self.assertEqual(args[26],"true")
            self.assertEqual(args[25],"false")
            (out / "status.toml").write_text('step=1\nstate="target"\n')
        with (
            patch.object(sys, "argv", argv),
            patch.object(cli, "provenance", return_value=({"files": {}, "git":"test", "args":argv[1:]}, b"")),
            patch.object(cli, "julia", worker),
            patch.object(sys, "stdout", io.StringIO()),
        ):
            cli.main()
        self.assertIn("--precond-lw", json.loads((out / "events.jsonl").read_text())["args"])

    def test_thermal_correction_requires_fixed_cloud_and_tables(self):
        out = self.root / "cloud"
        for option in ("--correct-thermal-groups", "--compensated-atomic-lines"):
            argv = ["titan","run","z19",option,"--out",str(out)]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"h2-tables"):
                cli.main()
            argv[2] = "abn02"
            argv.extend(["--h2-tables",str(self.root)])
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"fixed"):
                cli.main()
        self.assertFalse(out.exists())

    def test_spectrum_requires_fresh_verified_tables(self):
        out = self.root / "cloud"
        argv = ["titan","run","z19","--out",str(out),"--h2-spectrum","racppk"]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"h2-tables"):
            cli.main()
        self.assertFalse(out.exists())
        for command in ("resume","branch"):
            args = ["titan",command,str(out),"--h2-spectrum","racppk"]
            if command=="branch":
                args.extend(["--out",str(self.root/"branch")])
            with patch.object(sys,"argv",args), patch.object(sys,"stderr",io.StringIO()), self.assertRaises(SystemExit):
                cli.main()

    def test_line_iteration_requires_coupled_transfer(self):
        out = self.root / "unused"
        argv = ["titan", "run", "eulerian", "--out", str(out), "--nz", "12",
                "--h2-iteration", "secant"]
        with patch.object(sys, "argv", argv), self.assertRaisesRegex(ValueError, "h2-tables"):
            cli.main()
        self.assertFalse(out.exists())

    def test_midpoint_prediction_requires_fixed_cloud(self):
        out = self.root / "unused"
        argv = ["titan","run","z19","--out",str(out),"--h2-iteration","midpoint_secant"]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"h2-tables"):
            cli.main()
        for problem,extra in (("abn02",[]),("z19",["--mesh","adaptive"])):
            args = argv[:2]+[problem]+argv[3:]+extra+["--h2-tables",str(self.root)]
            with patch.object(sys,"argv",args), self.assertRaisesRegex(ValueError,"fixed"):
                cli.main()
        self.assertFalse(out.exists())

    def test_population_start_requires_tables_and_fixed_grid(self):
        out = self.root / "unused"
        argv = ["titan","run","z19","--out",str(out),"--h2-local-start"]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"h2-tables"):
            cli.main()
        args = argv+["--mesh","adaptive","--h2-tables",str(self.root)]
        with patch.object(sys,"argv",args), self.assertRaisesRegex(ValueError,"fixed"):
            cli.main()
        self.assertFalse(out.exists())

    def test_core_requires_a_fresh_log_grid(self):
        for problem,n in (("z19",0),("eulerian",12),("abn02",2)):
            argv = ["titan","run",problem,"--out",str(self.root/"unused"),
                    "--nz","12","--core-cells",str(n)]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"core-cells"):
                cli.main()
        self.assertFalse((self.root/"unused").exists())

    def test_band_uses_parent_shell_numbers(self):
        out = self.root / "band"
        args = ["titan","run","z19","--out",str(out),"--nz","12","--core-cells","2"]
        for flags in (["--refine-band","2","5","2"], ["--refine-band","8","11","2"],
                      ["--refine-band","5","6","1"], ["--refine-band","5","6","2","--refine-log","5","2"]):
            with patch.object(sys,"argv",args+flags), self.assertRaisesRegex(ValueError,"refine-"):
                cli.main()
        self.assertFalse(out.exists())
        argv = args + ["--refine-band","5","6","2","--refine-log","3","2","--grade-log","2"]
        meta = {"files": {}, "git": "test", "args": argv[1:]}
        def worker(*cmd):
            self.assertIn("--refine-band=5,6,2", cmd)
            self.assertIn("--refine-log=3,2", cmd)
            self.assertIn("--grade-log=2", cmd)
            (out / "status.toml").write_text('step=1\nstate="target"\n')
        with (patch.object(sys,"argv",argv), patch.object(cli,"provenance",return_value=(meta,b"")),
              patch.object(cli,"julia",worker), patch.object(sys,"stdout",io.StringIO())):
            cli.main()

    def test_grade_requires_both_sides_of_prefix(self):
        out = self.root / "unused"
        args = ["titan","run","z19","--out",str(out),"--nz","12"]
        for flags in (["--grade-log","1"],["--bisect-log","3","--grade-log","0"],
                      ["--refine-log","2","4","--grade-log","4"],
                      ["--bisect-log","1","--grade-log","3"],
                      ["--refine-log","4","2","--refine-band","5","6","2","--grade-log","2"]):
            with patch.object(sys,"argv",args+flags), self.assertRaisesRegex(ValueError,"grade-log"):
                cli.main()
        self.assertFalse(out.exists())

    def test_log_bisection_requires_space_and_a_log_grid(self):
        out = self.root / "unused"
        for problem,n,spacing in (("z19",-1,"log"),("z19",6,"log"),
                                  ("abn02",1,"log"),("eulerian",2,"sinh")):
            argv = ["titan","run",problem,"--out",str(out),"--nz","12",
                    "--bisect-log",str(n),"--spacing",spacing]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"bisect-log"):
                cli.main()
        self.assertFalse(out.exists())

    def test_red_density_is_a_red_inflow_choice(self):
        for problem,opts in (("z19",["--cloud-msun","20000"]),("abn02",[]),("eulerian",[])):
            argv = ["titan","run",problem,"--out",str(self.root/"unused"),"--red-density",*opts]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"red-density"):
                cli.main()
        self.assertFalse((self.root/"unused").exists())

    def test_extent_is_positive_and_for_fresh_clouds(self):
        for problem,m in (("eulerian","0"),("z19","nan"),("eulerian","inf"),("abn02","20000")):
            argv = ["titan","run",problem,"--out",str(self.root/"unused"),"--cloud-msun",m]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"cloud-msun"):
                cli.main()
        self.assertFalse((self.root/"unused").exists())

    def test_support_mass_requires_fresh_eulerian_z19(self):
        for problem,m,extra in (("eulerian","1",[]),("z19","1",["--mesh","adaptive"]),
                                ("z19","0",[]),("z19","nan",[]),("z19","inf",[])):
            argv = ["titan","run",problem,"--out",str(self.root/"unused"),"--support-msun",m,*extra]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"support-msun"):
                cli.main()
        self.assertFalse((self.root/"unused").exists())

    def test_no_convection_is_an_explicit_cloud_control(self):
        for problem,extra in (("eulerian",[]),("abn02",[]),("z19",["--alpha-t","0"])):
            argv = ["titan","run",problem,"--out",str(self.root/"unused"),"--no-convection",*extra]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"no-convection"):
                cli.main()
        self.assertFalse((self.root/"unused").exists())

    def test_invalid_diffusion_rejected_before_launch(self):
        for value in ["-0.01", "inf", "nan"]:
            argv = ["titan","run","z19","--out",str(self.root/"unused"),"--alpha-t",value]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"alpha-t"):
                cli.main()
        self.assertFalse((self.root/"unused").exists())

    def test_smooth_grid_requires_one_central_shell(self):
        for problem,n in (("abn02",1),("z19",4)):
            argv = ["titan","run",problem,"--out",str(self.root/"unused"),
                    "--spacing","sinh","--core-cells",str(n)]
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"spacing"):
                cli.main()
        self.assertFalse((self.root/"unused").exists())

    def test_coupled_inputs_ignore_only_generated_tables(self):
        data = self.root / "data"
        data.mkdir()
        physical = data / "profile.h5"
        physical.touch()
        (data / "fe_lte_X750000_Y250000_Z0_v4.h5").touch()
        (data / "fe_lte_X750000_Y250000_Z0_v4.h5.tmp.42").touch()
        with patch.object(cli, "ROOT", self.root):
            self.assertEqual(list(cli.source_files("data")), [physical])

    def test_writer(self):
        with (
            cli.writer(self.root),
            self.assertRaises(FileExistsError),
            cli.writer(self.root),
        ):
            self.fail("overlapping writer")
        self.assertFalse((self.root / ".writer").exists())

    def test_opaque_core_inputs(self):
        out = self.root/"unused"
        argv = ["titan","run","z19","--out",str(out),"--h2-opaque-core"]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"h2-tables"):
            cli.main()
        with patch.object(sys,"argv",argv+["--mesh","adaptive"]), self.assertRaisesRegex(ValueError,"fixed"):
            cli.main()
        (self.root/"latest.toml").touch()
        (self.root/"config.toml").write_text('[mesh]\nmode="lagrangian"\n')
        argv = ["titan","branch",str(self.root),"--out",str(out),"--h2-opaque-core"]
        with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"fixed"):
            cli.main()
        self.assertFalse(out.exists())

    def test_branch_pins_read_only_parent(self):
        self.check_parent([])

    def test_branch_can_change_iteration_without_changing_parent(self):
        tables = self.root/"tables"
        tables.mkdir()
        options = ["--h2-tables",str(tables),"--h2-iteration","midpoint_secant","--h2-local-start","--h2-opaque-core"]
        original = cli.read
        def read(path):
            return {} if path.name=="tables.toml" else original(path)
        with patch.object(cli,"read",read):
            self.check_parent(options)
        with patch.object(sys,"argv",["titan","resume",str(self.root/"src"),*options]), \
             patch.object(sys,"stderr",io.StringIO()), self.assertRaises(SystemExit):
            cli.main()

    def test_branch_rejects_prediction_without_fixed_trbdf2(self):
        (self.root/"latest.toml").touch()
        out = self.root/"unused"
        argv = ["titan","branch",str(self.root),"--out",str(out),"--h2-local-start"]
        for mesh,method in (("lagrangian","trbdf2"),("eulerian","be")):
            (self.root/"config.toml").write_text(f'[mesh]\nmode="{mesh}"\n[solver]\nintegrator="{method}"\n')
            with patch.object(sys,"argv",argv), self.assertRaisesRegex(ValueError,"TR-BDF2"):
                cli.main()
            self.assertFalse(out.exists())

    def check_parent(self,options):
        src = self.root / "src"
        child = self.root / "child"
        (src / "ck").mkdir(parents=True)
        ck = src / "ck/step.h5"
        ck.write_bytes(b"test state")
        (src / "latest.toml").write_text(f'file="step.h5"\nsha256="{cli.sha(ck)}"\n')
        config = "[microphysics]\n"
        if options:
            config += 'h2_tables_sha256="pinned"\n[mesh]\nmode="eulerian"\n[solver]\nintegrator="trbdf2"\nh2_iteration="secant"\n'
        (src / "config.toml").write_text(config)
        for name in ("boundary.toml", "provenance.json"):
            (src / name).touch()
        argv = ["titan", "branch", str(src), "--out", str(child), "--rtol", "0.005", *options]
        meta = {"files": {}, "git": "test", "args": argv}

        def fake_julia(script, action, out, source, *args):
            self.assertEqual(action, "branch")
            self.assertEqual(Path(source), child / "parent")
            self.assertEqual(
                (Path(source) / "ck/step.h5").read_bytes(), ck.read_bytes()
            )
            self.assertEqual(args[1], 0.005)
            self.assertEqual(args[21], "midpoint_secant" if options else "")
            self.assertEqual(args[27], "true" if options else "false")
            self.assertEqual("--h2-opaque-core" in args, bool(options))
            self.assertEqual((Path(source)/"config.toml").read_text(),config)
            (out / "status.toml").write_text('step=1\nstate="target"\nr_ph=nan\n')

        with (
            cli.writer(src),
            patch.object(sys, "argv", argv),
            patch.object(cli, "provenance", return_value=(meta, b"")),
            patch.object(cli, "julia", fake_julia),
            patch("builtins.print"),
        ):
            cli.main()
        self.assertEqual(
            json.loads((child / "provenance.json").read_text())["parent"]["sha256"],
            cli.sha(ck),
        )
        self.assertIsNone(cli.info(child)["r_ph"])
        self.assertEqual((src/"config.toml").read_text(),config)
        self.assertFalse(cli.info(child)["writer_lock"])

    def test_coupled_resume_requires_tables_before_launch(self):
        (self.root / "latest.toml").touch()
        (self.root / "config.toml").write_text('[microphysics]\nh2_tables_sha256 = "pinned"\n')
        with (
            patch.object(sys, "argv", ["titan", "resume", str(self.root)]),
            patch.object(cli, "julia") as worker,
            self.assertRaisesRegex(ValueError, "h2-tables"),
        ):
            cli.main()
        worker.assert_not_called()

    def test_collision_continuum_needs_verified_data(self):
        with (
            patch.object(sys, "argv", ["titan", "run", "z19", "--cia", "--out", str(self.root/"unused")]),
            patch.object(cli, "julia") as worker,
            self.assertRaisesRegex(ValueError, "h2-tables"),
        ):
            cli.main()
        worker.assert_not_called()
        self.assertFalse((self.root/"unused").exists())
        (self.root / "latest.toml").touch()
        (self.root / "config.toml").write_text('[microphysics]\ncia_tables_sha256 = "changed"\n')
        with (
            patch.object(sys, "argv", ["titan", "resume", str(self.root)]),
            patch.object(cli, "julia") as worker,
            self.assertRaisesRegex(ValueError, "different CIA"),
        ):
            cli.main()
        worker.assert_not_called()

    def test_resume_requires_matching_inputs(self):
        (self.root / "config.toml").write_text("[microphysics]\n")
        (self.root / "latest.toml").touch()
        cli.emit(self.root / "provenance.json", {"files": {"src/State.jl": "changed"}})
        with (
            patch.object(sys, "argv", ["titan", "resume", str(self.root)]),
            patch.object(cli, "provenance", return_value=({"files": {}}, b"")),
            self.assertRaisesRegex(ValueError, "Changed files"),
        ):
            cli.main()


if __name__ == "__main__":
    unittest.main()
