"""Synthetic pass and veto cases for the native cloud observer's reductions."""
import math
import unittest

from check_native_cloud_lw import attempts


def trial(dt, lw, density, other):
    peak = max(lw, density)
    scores = dict(E=lw, E1=0, E2=0, E3=lw, E4=0, E5=0, E6=0,
                  rho=density, T=0, w=0, u=0, x=0, y=0)
    errors = [dict(family=k, component=3 if k=="E3" else 0, value=v, dt=dt,
                   limit=1.2, emax=peak) for k,v in scores.items()]
    gamma = 2-math.sqrt(2)
    corrections = [dict(dt=gamma*dt, theta=0.5, dmax=max(2e-6,other), lw=2e-6,
                        nonlw=other, residual=0, other=0),
                   dict(dt=(1-gamma)/(2-gamma)*dt, theta=1., dmax=1e-7, lw=1e-7,
                        nonlw=0, residual=2e-5, other=0)]
    return errors, corrections


class NativeCloud(unittest.TestCase):
    def test_lw_rejection_and_retry(self):
        weak = trial(1., 1e-13, 0.6, 3e-6)
        strong = trial(2., 1.4, 0.7, 0.)
        cost = dict(step=40, rejected_error=1, dt_s=1., newton=2, error_estimate=0.6)
        errors, corrections = [a+b for a,b in zip(strong, weak)]
        rejected, accepted = attempts(cost,errors,corrections,1e-6)
        self.assertEqual((rejected["winner"],rejected["accepted"]),("E3",0))
        self.assertEqual(rejected["without_lw"],0.7)
        self.assertEqual(rejected["lw_only_update"],1)
        self.assertEqual(rejected["lw_only_residual"],1)
        self.assertEqual((accepted["winner"],accepted["accepted"]),("rho",1))
        self.assertEqual(accepted["lw_only_update"],0)
        self.assertEqual(accepted["error"],accepted["without_lw"])
        with self.assertRaises(ValueError):
            list(attempts(cost,*weak,1e-6))
        with self.assertRaises(ValueError):
            list(attempts(cost,errors,corrections[1:],1e-6))


if __name__=="__main__":
    unittest.main()
