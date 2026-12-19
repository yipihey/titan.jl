import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_cloud_momentum import B, C, balance, interval_balance, absolute_residual


class MomentumBudget(unittest.TestCase):
    def setUp(self):
        # A constant force of 6 for two seconds, acting on changing
        # dual mass M(t)=1+1.5t. The velocity stays exactly 4.
        gamma = 2 - math.sqrt(2)
        self.tr = dict(old_g=1., old_u=4., new_g=1+3*gamma, new_u=4.,
                       eval_g=1+1.5*gamma, gravity=-1., pressure=1+6/(1+1.5*gamma), advection=0.,
                       viscosity=0., radiation=0., excess_accel=0.)
        # Round the synthetic old mass in the same order as the solver.
        mid = self.tr["new_g"]
        self.end = dict(old_g=mid+B*(mid-1), old_u=4., new_g=4., new_u=4.,
                        eval_g=4., gravity=-1., pressure=2.5, advection=0.,
                        viscosity=0., radiation=0., excess_accel=0.)

    def test_changing_mass(self):
        result = balance(self.tr, self.end, 2.)
        self.assertEqual(result["momentum_mean"], 1.5)
        self.assertAlmostEqual(result["force_mean"], 1.5)
        self.assertAlmostEqual(result["accounting_error"], 0.)

    def test_finite_residual_is_measured(self):
        self.end.update(pressure=-1., excess_accel=-3.5)
        result = balance(self.tr, self.end, 2.)
        self.assertLess(result["end_accel"], 0.)
        self.assertGreater(result["momentum_mean"], 0.)
        self.assertAlmostEqual(result["residual_mean"], -3.5*(1-1/math.sqrt(2)))
        self.assertAlmostEqual(result["accounting_error"], 0.)

    def test_interval_uses_final_mass(self):
        # Momentum goes 2 -> 6 -> 3 as mass changes 1 -> 3 -> 2.
        def substep(dt,m0,u0,m1,u1,force,error):
            return dict(dt_used=dt,old_g=m0,old_u=u0,new_g=m1,new_u=u1,
                        force_mean=force,pressure=force,residual_mean=error,absolute_residual=abs(error),
                        gravity=0.,radiation=0.,viscosity=0.,advection=0.)
        result = interval_balance([substep(2.,1.,2.,3.,2.,1.,1/3),
                                   substep(1.,3.,2.,2.,1.5,-1.5,0.)])
        self.assertAlmostEqual(result["momentum_mean"],1/6)
        self.assertAlmostEqual(result["residual_mean"],1/3)
        self.assertAlmostEqual(result["mass_term"],-1/3)
        self.assertAlmostEqual(result["du_dt"],-1/6)
        self.assertAlmostEqual(result["absolute_residual"],1/3)
        self.assertAlmostEqual(result["accounting_error"],0.)

    def test_opposite_stage_errors_remain_visible(self):
        tr = dict(eval_g=1.,excess_accel=C)
        end = dict(new_g=1.,excess_accel=-(1-C))
        self.assertAlmostEqual(absolute_residual(tr,end),2*C*(1-C))

    def test_wrong_force_or_history(self):
        for key, value in (("old_u", 2.), ("pressure", 3.), ("viscosity", math.nan)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                balance(self.tr, dict(self.end, **{key:value}), 2.)
        with self.assertRaises(ValueError):
            balance(dict(self.tr, eval_g=2.5), self.end, 2.)
