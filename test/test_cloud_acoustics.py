import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_acoustics import measure, log_rate
from force_window import TERMS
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
