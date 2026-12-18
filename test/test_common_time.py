import unittest
from fractions import Fraction

from cloud_common_time import bracket, time, work


class CommonTime(unittest.TestCase):
    def test_exact_subdivision(self):
        from check_adaptive_exchange import subdivide
        t=2.0**46
        # All the substeps are smaller than half a high-word spacing.
        steps=[dict(time_s=t,time_lo_s=0.00390625,dt_s=0.00390625)]
        self.assertEqual(subdivide((t,0.),steps,2),[(t,0.001953125),(t,0.00390625)])
        steps[0]["time_lo_s"]=0.
        with self.assertRaisesRegex(ValueError,"missed a parent clock"):
            subdivide((t,0.),steps,2)

    def test_hydrogen_density_milestone(self):
        from cloud_spectrum import density_crossing
        cfg={"microphysics":{"x_primordial":0.75}}
        states=[dict(logn_c=x) for x in (11.9,12.,12.12,12.15)]
        self.assertEqual(density_crossing(states,cfg,12),3)

    def test_irregular_quadratic_integrals(self):
        from check_inner_collapse import match

        # The mass and the temperature integral are quadratic. Their
        # ratio is not. A fit to temperature itself fails this test.
        def shell(t):
            return dict(mass_g=1+t*t,temperature_mass_g_K=8+t,
                        hydrogen=2+t*t,molecules=0.25,u_cm_s=t,
                        neutral_molecules_s=-1.,net_molecules_s=0.,
                        line_erg_s=1.,gas_loss_erg_s=1.)
        w=Fraction(1,2)
        data={r["field"]:r for r in match(shell(float(w)),shell(-2),shell(0),
                                           shell(1),shell(3),w,-2.,3.)}
        self.assertEqual(data["T_mass_K"]["base"],8.5/1.25)
        self.assertEqual(data["T_mass_K"]["fine"],8.5/1.5)
        for r in data.values():
            self.assertEqual(r["base"],r["earlier_fit"])
            self.assertEqual(r["base"],r["later_fit"])

    def test_subtick_bracket(self):
        # All high words are the same. A comparison of just those words
        # would return the wrong endpoint and could hide a mistimed replay.
        states = [dict(time_s=2**46,time_lo_s=lo) for lo in (0.,0.001,0.003)]
        self.assertEqual(bracket(states,time(states[1])),(1,1,0.))
        t = (time(states[1])+time(states[2]))/2
        self.assertEqual(bracket(states,t),(1,2,Fraction(1,2)))
        with self.assertRaises(ValueError):
            bracket(states,time(states[0])-Fraction(1,10**6))
        with self.assertRaises(ValueError):
            bracket(states,time(states[-1])+Fraction(1,10**6))

    def test_complete_step_accounting(self):
        states = [dict(time_s=i,time_lo_s=0.) for i in (0,1,3,4)]
        costs = [dict(step=i+1,wall_s=2,gmres=6,accepted=5,newton=3,
                      h2_transfers=5,rejected_newton=1,rejected_error=0,
                      escape=2.,imbalance=(-1.)**i) for i in range(3)]
        result = work("control","late",states,costs,1,3)
        self.assertEqual((result["first"],result["last"]),(2,3))
        self.assertEqual(result["physical_s"],3.)
        self.assertEqual(result["physical_per_wall"],0.75)
        self.assertEqual(result["other_gmres"],2)
        self.assertEqual(result["imbalance_erg"],0.)
        self.assertEqual(result["abs_erg"],2.)


if __name__=="__main__":
    unittest.main()
