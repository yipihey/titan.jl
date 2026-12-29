import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_cloud_states import check_control, compare, differences, checkpoint_time


class CloudStates(unittest.TestCase):
    def test_h2_solver_switches(self):
        for key in ("h2_precond_reuse","h2_opaque_core"):
            with self.subTest(key=key):
                self.check_h2_switch(key)

    def check_h2_switch(self,key):
        old = '"[solver]"'
        new = f'"[solver]\n{key} = true"'
        state = dict(r=[0.,1.,2.],T=[300.,400.])
        def run(left,right):
            with patch("compare_cloud_states.read",side_effect=[(s,(1.,0.),state) for s in (left,right)]):
                return list(compare("a","b",**{key:True}))
        self.assertTrue(run(old,new))
        for a,b in ((new,new),(old,old),(old,new.replace("true","false")),(old,new.replace("true","1")),
                    (old,new.replace("true","true\ndterr_rtol = 0.2"))):
            with self.assertRaises(ValueError):
                run(a,b)

    def test_isotope_pair(self):
        old = '"[hydro]\n[solver]"'
        new = '"[hydro]\nbalanced_isotope_flux = true\n[solver]\nisotope_projection = \'underflow\'"'
        state = dict(r=[0.,1.,2.],Y_nuc_2=[1e-7,1e-10])
        def run(left,right):
            with patch("compare_cloud_states.read",side_effect=[(s,(1.,0.),state) for s in (left,right)]):
                return list(compare("a","b",balanced_isotopes=True))
        self.assertTrue(run(old,new))
        for wrong in (old,new.replace("underflow","extended"),new.replace("true","false"),
                      new.replace("[solver]","gravity = 'none'\n[solver]")):
            with self.assertRaises(ValueError):
                run(old,wrong)
        with self.assertRaises(ValueError):
            run(new,new)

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
