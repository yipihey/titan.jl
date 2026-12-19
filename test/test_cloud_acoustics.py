import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory
import contextlib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_acoustics import fixed_steps, measure, log_rate, peak_change, central_flow
from force_window import TERMS
from cloud_impulse import increments, sample, velocity_budget
from check_cloud_energy import compare, shell_volume


class CloudAcoustics(unittest.TestCase):
    def setUp(self):
        # The new dual mass is half the original mass. Both face speeds
        # and the shell temperature have doubled. Momentum is unchanged.
        self.s = dict(r=[0.,2.,4.],u=[0.,4.,-1.],rho=[1.,1.],T=[10.,5.])
        self.old = dict(self.s,u=[0.,2.,-1.],rho=[2.,2.],T=[5.,5.])
        self.f = dict(u=[2.e-5],logT=[1.],logrho=[0.],cv_mach=[.5],
                      cv_heat=[3.],h2_line_net=[2.])
        self.f.update({"mom_"+key:[v] for key,v in zip(TERMS,(-1,3,0,0,-1,1),strict=True)})

    def test_fixed_grid_clock(self):
        mesh = dict(mode="eulerian",geometry="spherical",regular_centre=True)
        # One second is below the floating point spacing at this epoch.
        epoch = float(2**54)
        with TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            root = Path(tmp)
            (root/"export").mkdir()
            perf = root/"export/perf.csv"
            def run(start,end,precise=True,tail=1.):
                perf.write_text("step,t_s,dt_s"+(",time_lo_s" if precise else "")+"\n")
                row = dict(step=1,t_s=end,dt_s=1.)
                if precise:
                    row["time_lo_s"] = tail
                read.side_effect = [(1,start,self.old),(1,end,self.s)]
                clock.side_effect = [(0,start,1.,0.),(1,end,1.,1.)] if precise else [(0,start,1.),(1,end,1.)]
                frames.return_value = [({},row)]
                return list(fixed_steps(root,1,1))
            def mock(name):
                return stack.enter_context(patch("cloud_acoustics."+name))
            clock,read,frames = map(mock,("clock","read","frames_for_steps"))
            mock("checkpoint_config").return_value = dict(mesh=mesh)
            self.assertEqual(run(epoch,epoch)[0][3],1.)
            with self.assertRaises(ValueError):
                run(epoch,epoch,tail=0.)
            with self.assertRaises(ValueError):
                run(epoch,epoch,precise=False)
            self.assertEqual(run(0.,1.,precise=False)[0][2],1.)

    def test_central_flow(self):
        def sample(u1, u2):
            s = dict(self.s, u=[0.,u1,u2])
            f = dict(self.f, u=[u1/2e5], cv_mach=[abs(u1)/8])
            return central_flow(f,self.old,s,1)

        row = sample(-4.,-8.)
        self.assertEqual(row["q1_per_s"], -2.)
        self.assertEqual(row["relative_gap"], 0.)
        self.assertEqual(row["du1_cm_s"], -6.)
        self.assertEqual(row["reversing_faces"], 1)
        self.assertEqual(sample(-4.,4.)["reversing_faces"], 2)
        self.assertEqual(sample(0.,0.)["reversing_faces"], 0)
        self.assertEqual(sample(-4.,4.)["relative_gap"], 1.5)
        self.assertEqual(sample(0.,4.)["relative_gap"], 1.)
        self.assertIsNone(sample(0.,0.)["relative_gap"])
        self.s["r"][2] = self.s["r"][1]
        with self.assertRaisesRegex(ValueError, "increasing central radii"):
            sample(0.,0.)

    def test_peak_density_change(self):
        # Equal absolute log changes use the first shell.
        self.old["rho"][1] = 0.5
        self.assertEqual(peak_change(self.f,self.old,self.s,3)["shell"],1)
        self.old["rho"][1] = 0.25
        for key,value in dict(u=1.5e-5,logT=math.log10(5),logrho=0.,cv_mach=.25,
                              cv_heat=-7.,h2_line_net=8.).items():
            self.f[key].append(value)
        row = peak_change(self.f,self.old,self.s,3)
        self.assertEqual(row["shell"],2)
        self.assertAlmostEqual(row["dlnrho"],math.log(4))
        self.assertEqual(row["dlnT"],0)
        self.assertEqual(row["dt_over_sound"],9.)
        self.assertEqual(row["dt_over_flow"],2.25)
        self.assertEqual(row["conv_erg_g_s"],-7.)
        self.assertEqual(row["line_loss_erg_g_s"],8.)
        self.f["u"][1] = 0.
        with self.assertRaisesRegex(ValueError,"Checkpoint mismatch"):
            peak_change(self.f,self.old,self.s,3)

    def test_impulse_and_changing_mass(self):
        # Over two seconds a linear force from 2 to 6 adds 8 to momentum.
        # The face mass doubles, so velocity only increases by 0.5.
        left = dict.fromkeys(TERMS,0.)
        left.update(pressure=2.,net=2.)
        right = dict(left,pressure=6.,net=6.)
        budget = velocity_budget((2.,3.,left),(4.,3.5,right),[increments(left,right,2.)])
        self.assertEqual(budget["pressure"],2.)
        self.assertEqual(budget["mass_term"],-1.5)
        self.assertEqual(budget["du_cm_s"],0.5)
        self.assertEqual(budget["residual_cm_s"],0.)
        with self.assertRaises(ValueError):
            increments(left,right,0.)

    def test_impulse_face(self):
        m,u,f = sample(self.s,self.f,1)
        self.assertEqual(u,4.)
        self.assertEqual(f["pressure"],3*m)
        for face in (0,2):
            with self.assertRaises(ValueError):
                sample(self.s,self.f,face)

    def test_pressure_and_rates(self):
        result = measure(self.f,self.old,self.s,1)
        self.assertEqual(result["mean_momentum_rate_per_g"],0)
        self.assertAlmostEqual(result["delta_pressure"],8.)
        self.assertEqual(result["dt_over_sound"],2)
        self.assertEqual(result["dlnT_per_crossing"],math.log(2)/2)
        self.assertEqual(result["dlnrho_per_crossing"],-math.log(2)/2)
        self.assertEqual(result["outer_cm"],2)
        self.assertEqual(result["outward_faces"],1)
        self.assertEqual(log_rate(1,5,5),0)

    def test_mean_velocity_and_stationary_limit(self):
        self.s["u"][0] = -1.e-9
        self.assertEqual(measure(self.f,self.old,self.s,1)["cs_cm_s"],4.-1.e-9)
        self.s["u"]=[0.,0.,1.]
        self.f.update(cv_mach=[0.],u=[0.])
        row = measure(self.f,self.old,self.s,1)
        for k in ("cs_cm_s","t_sound_s","dt_over_sound","dlnT_per_crossing","outer_cm"):
            self.assertIsNone(row[k])

    def test_shell_energy_and_pressure(self):
        # Two shells of unit mass density and volumes V and 7V.
        # At r=2, a pressure jump of 8 gives acceleration 3.
        frame = dict(self.f,cv_heat=[7,-1],h2_line_net=[2,0],L_conv=[0,0])
        a = dict(measure(frame,self.old,self.s,1),time_s=2,step=1)
        zones = [dict(step=1,time_s=2,zone=k+1,T_K=self.s["T"][k],rho=1,
                      mass_g=shell_volume(*self.s["r"][k:k+2]),
                      u_outer=self.s["u"][k+1],cs=4,pressure=p,
                      conv=frame["cv_heat"][k],line=-frame["h2_line_net"][k])
                 for k,p in enumerate((9,1))]
        row = compare(a,zones,frame,self.s)
        self.assertAlmostEqual(row["pressure_acc"],3)
        self.assertAlmostEqual(row["face_flux"],-14/3)
        self.assertAlmostEqual(row["flux_over_rho_cs3"],-14/(3*4**3))
        self.assertAlmostEqual(row["centre_conv_erg_s"],-row["adjacent_conv_erg_s"])
        for key,value in (("pressure",8),("zone",2),("conv",1),("line",2),("cs",8)):
            with self.subTest(key=key),self.assertRaises(ValueError):
                compare(a,[dict(zones[0],**{key:value}),zones[1]],frame,self.s)

    def test_inconsistent_sources(self):
        for key,value in (("mom_net",0.),("cv_mach",-1.),("u",2.),("logrho",1.)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                measure(dict(self.f,**{key:[value]}),self.old,self.s,1)
        self.assertRaises(ValueError,measure,self.f,dict(self.old,r=[0.,2.,5.]),self.s,1)


if __name__=="__main__":
    unittest.main()
