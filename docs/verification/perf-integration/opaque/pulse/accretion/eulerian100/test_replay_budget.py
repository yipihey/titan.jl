import unittest

from replay_budget import accounting, structure


class ReplayBudget(unittest.TestCase):
    def setUp(self):
        self.steps = []
        self.details = []
        for label,i in (("both",1),("both",2),("restart",2)):
            self.steps.append(dict(label=label,step=i,time=i,time_lo=0,dt_used=1,wall=2,
                transfers=4,gmres=5,closure=1e-7,compile=0,escaped_erg=6,held_erg=6,imbalance=(-1)**i))
            self.details.append(dict(label=label,step=i,reject_newton=0,reject_error=i-1,
                                     bytes=1000,gc_s=0))

    def budget(self):
        return accounting(self.steps,self.details,0,(0.,0.),(2.,0.),1e-6)

    def test_restart_exclusion(self):
        b = self.budget()
        self.assertEqual(b["wall_s"],4)
        self.assertEqual(b["retried_wall_s"],2)
        self.assertEqual(b["allocated_GB"],2e-6)
        self.assertEqual((b["imbalance_erg"],b["unsigned_erg"]),(0,2))

    def test_corrupt_logs(self):
        for i,key,value in [(0,"time_lo",.01),(1,"closure",2e-6),(2,"held_erg",7),
                            (1,"wall",float("nan")),(2,"label","both")]:
            with self.subTest(key=key):
                old = self.steps[i][key]
                self.steps[i][key] = value
                with self.assertRaises(ValueError):
                    self.budget()
                self.steps[i][key] = old

    def test_face_and_shell_radii(self):
        a = dict(rho=[2.,1.],T=[5.,2.],x_chem_2=[.4,.2],r=[0.,1.,2.],
                 u=[0.,1.,2.],F_2=[0.,0.,0.])
        b = dict(a,T=[4.,2.],u=[0.,2.,2.])
        d = structure(b,a)
        self.assertEqual(d["T_radius_Rsun"],d["u_radius_Rsun"])
        self.assertEqual(d["F_2_rel_sup"],"")
        self.assertEqual(d["T_rel_sup"],.2)

    def test_core_mass_band(self):
        from replay_budget import core, MSUN, RSUN
        # Equal shell densities, with the upper cut halfway through shell two.
        state = dict(m=[0, .0004*MSUN, .0016*MSUN],
                     r=[0, RSUN, 4**(1/3)*RSUN], T=[100., 400.])
        band = core(state)
        self.assertAlmostEqual(band["T_1em4_1em3_K"], 300.)
        self.assertEqual(band["band_cells"], 2)
        self.assertAlmostEqual(band["R_1em3_Rsun"], 2.5**(1/3))
        for bad in (dict(m=[0,1,2]), dict(r=[0,2,1]), dict(T=[1,float("nan")])):
            with self.assertRaises(ValueError):
                core(dict(state,**bad))
