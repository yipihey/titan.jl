import math
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_cloud_states import check_control, compare, differences, checkpoint_time, checkpoint_frames


class CloudStates(unittest.TestCase):
    def test_density_remainders(self):
        old = '"[hydro]\n[ radiation ]"'
        new = '"[hydro]\ncompensated_density = true\n[ radiation ]"'
        a = dict(r=[0.,1.,2.],rho=[1.,1.])
        b = dict(a,rho_lo=[0.,2**-59])
        def run(**flags):
            with patch("compare_cloud_states.read",side_effect=[(old,(1.,0.),a),(new,(1.,0.),b)]):
                return {r["field"]:r for r in compare("a","b",**flags)}
        with self.assertRaises(ValueError):
            run()
        result = run(compensated_density=True)
        self.assertEqual(result["rho"]["max_abs"],2**-59)
        self.assertEqual(result["rho"]["max_abs_index"],2)
        self.assertEqual(checkpoint_time('"titan-v2.4"',dict(time=1,time_lo=0)),(1.,0.))
        with self.assertRaises(ValueError):
            run(compensated_density=True,refine_time=True)

    def test_profile_performance_checkpoint_clock(self):
        # In Run 95 a new state can share the previous high word.
        t, lo = 137410661507674.42, 0.002112527509561076
        self.assertEqual(t+lo,t)
        with TemporaryDirectory() as folder:
            root = Path(folder)
            (root/"export").mkdir()
            def pair(frame,perf,checkpoint):
                header, value = ("","") if perf is None else (",time_lo_s",f",{perf}")
                (root/"export/perf.csv").write_text(f"step,t_s{header}\n1,{t}{value}\n")
                with patch("force_window.saved_frames",return_value=[(1,(t,frame),{})]) as frames, \
                     patch("compare_cloud_states.read",return_value=("cfg",(t,checkpoint),{})) as read:
                    data = list(checkpoint_frames(root,1,1))
                    frames.assert_called_once_with(root,1,1,precise=True)
                    read.assert_called_once_with(root/"ck/ck_000000001.h5",precise=True)
                    return data
            self.assertEqual(len(pair(lo,lo,lo)),1)
            self.assertEqual(len(pair(0.,None,0.)),1)
            for args in ((0.,lo,lo),(lo,0.,lo),(lo,lo,0.),(lo,None,lo)):
                with self.assertRaises(ValueError):
                    pair(*args)

    def test_checkpoint_time(self):
        meta = dict(time="1")
        self.assertEqual(checkpoint_time('"titan-v2.0"',meta),(1.,0.))
        for x in (meta,dict(time="1",time_lo="1"),dict(time="1",time_lo="nan")):
            with self.assertRaises(ValueError):
                checkpoint_time('"titan-v2.1"',x)
        meta["time_lo"]=str(2**-60)
        self.assertEqual(checkpoint_time('"titan-v2.1"',meta),(1.,2**-60))
        self.assertEqual(checkpoint_time('"titan-v2.2"',meta),(1.,2**-60))
        self.assertEqual(checkpoint_time('"titan-v2.3"',meta),(1.,2**-60))

    def test_all_group_remainders(self):
        base='"[radiation]\ntransient_ir = true"'
        trial=base[:-1]+'\ncompensated_exchange = true"'
        a={"r":[0.,1.,2.],"E":[1.,2.,3.,4.],"E_1":[1.,3.],"E_2":[2.,4.],"ir_lo":[0.,2**-60]}
        b=dict(a,radiation_lo=[0.,-2**-58,2**-60,0.])
        def run(**flags):
            with patch("compare_cloud_states.read",side_effect=[(base,(1.,0.),a),(trial,(1.,0.),b)]):
                return {r["field"]:r for r in compare("a","b",**flags)}
        with self.assertRaises(ValueError):
            run()
        out=run(compensated_exchange=True)
        self.assertEqual(out["E_1"]["changed"],0)
        self.assertEqual(out["E"]["max_abs_index"],2)
        self.assertEqual(out["E_2"]["max_abs"],2**-58)
        self.assertEqual(out["E_2"]["max_abs_index"],1)

    def test_ir_remainders(self):
        cfg = '"[radiation]\ntransient_ir = true"'
        a = {"r":[0.,1.,2.], "E":[1.,2.,3.,4.], "E_1":[1.,3.]}
        b = dict(a,ir_lo=[0.,2**-60])
        with patch("compare_cloud_states.read", side_effect=[(cfg,(1.,0.),a),(cfg,(1.,0.),b)]):
            out = {x["field"]:x for x in compare("a","b")}
        self.assertEqual(out["E"]["max_abs_index"],3)
        self.assertEqual(out["E_1"]["max_abs_index"],2)
        self.assertEqual(out["E_1"]["max_abs"],2**-60)
        self.assertEqual(out["ir_lo"]["changed"],1)

    def test_transient_ir_only(self):
        def snap(control="", temp=54.5):
            cfg = f'"[radiation]\nt_cmb = {temp}\n{control}"'
            return cfg, (0.,0.), {"r":[0.,1.]}

        def run(trial):
            with patch("compare_cloud_states.read", side_effect=[snap(),trial]):
                return list(compare("a","b",transient_ir=True))

        enabled = "transient_ir = true"
        self.assertEqual(run(snap(enabled))[0]["changed"],0)
        for bad in (snap(),snap("transient_ir = false"),snap("transient_ir = 1"),snap(enabled,100)):
            with self.assertRaises(ValueError):
                run(bad)

    def test_solver_flag_only(self):
        def snap(flag="", tol=1e-6):
            cfg = f'"[solver]\nnewton_tol = {tol}\n{flag}"'
            return cfg, (0.,0.), {"r":[0.,1.]}

        def run(base,trial,**flags):
            with patch("compare_cloud_states.read", side_effect=[base,trial]):
                return list(compare("a","b",**flags))

        for key in ("precond_lw","compensated_atomic_lines"):
            flag,opts = key+" = true",{key:True}
            self.assertEqual(run(snap(),snap(flag),**opts)[0]["changed"],0)
            for a,b in ((snap(),snap()),(snap(flag),snap(flag)),(snap(),snap(key+" = 1")),
                        (snap(),snap(flag,1e-4))):
                with self.assertRaises(ValueError):
                    run(a,b,**opts)
        with self.assertRaises(ValueError):
            run(snap(),snap(flag),precond_lw=True,compensated_atomic_lines=True)

    def test_refine_lines_only(self):
        def snap(tol, time_tol=.005):
            cfg = f'"[solver]\nh2_coupling_tol = {tol}\ndterr_rtol = {time_tol}"'
            return cfg, (0.,0.), {"r":[0.,1.]}

        def run(trial, **flags):
            with patch("compare_cloud_states.read", side_effect=[snap(1e-6),trial]):
                return list(compare("a","b",refine_lines=True,**flags))

        self.assertEqual(run(snap(1e-7))[0]["changed"],0)
        for bad in (snap(1e-6),snap(1e-5),snap(0),snap("nan"),snap(1e-7,.001)):
            with self.assertRaises(ValueError):
                run(bad)
        with self.assertRaises(ValueError):
            run(snap(1e-7),refine_time=True)

    def test_midpoint_secant_only(self):
        def snap(method,tol=1e-6):
            cfg=f'"[solver]\nh2_iteration = "{method}"\nh2_coupling_tol = {tol}"'
            return cfg,(0.,0.),{"r":[0.,1.]}
        def run(a,b,**flags):
            with patch("compare_cloud_states.read",side_effect=[a,b]):
                return list(compare("a","b",midpoint_secant=True,**flags))
        base,trial=snap("secant"),snap("midpoint_secant")
        self.assertEqual(run(base,trial)[0]["changed"],0)
        for a,b in ((trial,base),(base,base),(base,snap("midpoint_secant",1e-7))):
            with self.assertRaises(ValueError):
                run(a,b)
        with self.assertRaises(ValueError):
            run(base,trial,refine_lines=True)

    def test_matched_ir_only(self):
        def snap(enabled="", transient="true"):
            cfg = f'"[radiation]\ntransient_ir = {transient}\n{enabled}"'
            return cfg, (0.,0.), {"r":[0.,1.]}

        def run(base,trial,flag):
            with patch("compare_cloud_states.read", side_effect=[base,trial]):
                return list(compare("a","b",**{flag:True}))

        for key in ("matched_ir","reconstruct_ir"):
            flag = f"{key} = true"
            self.assertEqual(run(snap(),snap(flag),key)[0]["changed"],0)
            for a,b in ((snap(),snap()),(snap(flag),snap(flag)),(snap(),snap(f"{key} = 1")),
                        (snap(),snap(flag+"\nflux_tie_hi = 2")),(snap("","false"),snap(flag,"false"))):
                with self.assertRaises(ValueError):
                    run(a,b,key)

    def test_convection_only(self):
        def snap(enabled, alpha=1, w=0.):
            cfg = f'"[convection]\nenabled = {enabled}\nalpha_t = {alpha}"'
            return cfg, (0.,0.), {"r":[0.,1.], "w":[0.,w]}

        def run(trial):
            with patch("compare_cloud_states.read", side_effect=[snap("true"),trial]):
                return list(compare("a","b",no_convection=True))

        self.assertEqual(run(snap("false"))[1]["changed"],0)
        for bad in (snap("true"),snap("0"),snap("false",0),snap("false",w=1.e-30)):
            with self.assertRaises(ValueError):
                run(bad)

    def test_time_refinement_is_explicit_and_only_changes_tolerance(self):
        def snapshot(tol, time=1., lo=0., grid=2., gravity="true", iterations=40):
            text = f'''   "[hydro]
           compatible_gravity_work = {gravity}
           [solver]
           gmres_max_iter = {iterations}
           dterr_rtol = {tol}
           "'''
            return text, (time,lo), {"r": [0., grid]}

        def run(trial, refine=True):
            with patch("compare_cloud_states.read", side_effect=[snapshot(.005), trial]):
                return list(compare("a", "b", refine_time=refine))

        self.assertEqual(run(snapshot(.00125))[0]["changed"], 0)
        with self.assertRaises(ValueError):
            run(snapshot(.00125), refine=False)
        for case in (snapshot(.005), snapshot(.01), snapshot(0), snapshot("nan"),
                     snapshot(.00125, time=2.), snapshot(.00125,lo=2**-60), snapshot(.00125, grid=3.),
                     snapshot(.00125, gravity="false"), snapshot(.00125, iterations=42)):
            with self.subTest(case=case), self.assertRaises(ValueError):
                run(case)

    def test_radiation_momentum_only(self):
        def config(hi,lo=.1,tol=.005):
            return {"radiation":{"flux_tie_hi":hi,"flux_tie_lo":lo},
                    "solver":{"dterr_rtol":tol}}
        ref = config(1.)
        check_control(ref,config(0.),momentum=True)
        for other in (config(1.),config(-1.),config(False),config(math.nan),
                      config(0.,lo=0.),config(0.,tol=.0025)):
            with self.subTest(other=other), self.assertRaises(ValueError):
                check_control(ref,other,momentum=True)
        with self.assertRaises(ValueError):
            check_control(config(0.),ref,momentum=True)
        with self.assertRaises(ValueError):
            check_control(ref,config(0.),diffusion=True,momentum=True)
        self.assertEqual(ref,config(1.))

    def test_diffusion_only(self):
        def config(alpha,mlt=1.5,tol=.005):
            return {"convection":{"alpha_t":alpha,"alpha_mlt":mlt},
                    "solver":{"dterr_rtol":tol}}
        ref = config(1.)
        for x in (0.,.01,2.):
            check_control(ref,config(x),diffusion=True)
        for other in [config(1.),config(-1.),config(True),config(math.inf),
                      config(math.nan),config(.01,mlt=2.),config(.01,tol=.0025)]:
            with self.subTest(other=other), self.assertRaises(ValueError):
                check_control(ref,other,diffusion=True)
        self.assertEqual(ref,config(1.))
        with self.assertRaises(ValueError):
            check_control(ref,config(.01))

    def test_signed_flux_and_tied_maximum(self):
        d = differences(1., "F_3", [10., -1., 1.], [9., 2., -2.])
        self.assertEqual(d["max_abs_index"], 2)
        self.assertEqual(d["reference_at_change"], -1.)
        self.assertEqual(d["trial_at_change"], 2.)
        self.assertEqual(d["relative_sup"], .3)
        self.assertEqual(d["trial_max_abs"], 9.)

    def test_zero_and_unchanged(self):
        d = differences(1., "E_1", [0.], [1.])
        self.assertIsNone(d["relative_sup"])
        self.assertEqual(d["max_abs_index"], 1)
        d = differences(1., "rho", [1.], [1.])
        self.assertEqual(d["max_fractional"], 0.)
        for key in ("max_abs_index", "reference_at_change", "trial_at_change"):
            self.assertIsNone(d[key])


if __name__ == "__main__":
    unittest.main()
