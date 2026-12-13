"""Independent limiting cases for the prescribed-velocity parcel experiment."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from parcel_history import coefficients, replay, response


def uniform(speed, loss=0., gradient=1.):
    # ell = 2 H_P = 2, delta = 1, g = 2 implies a = 1.  With
    # rho c_P T = 1 the reported flux is w (gradient - loss w).
    flux = speed*(gradient-loss*speed)
    return dict(zone=1,step=0,time_s=0.,speed=speed,g=2.,delta=1.,cp=1.,T=1.,
                rho=1.,ell=2.,a=1.,U=loss/2,sup=gradient,
                flux=flux,power=4*math.pi*flux,r_cm=1.)


class ParcelResponse(unittest.TestCase):
    def test_equilibrium(self):
        for loss in (0.,1.e-6,1.,1.e3):
            # Steady root from the archived velocity equation.
            w = 2/(loss+math.hypot(loss,2.))
            c = coefficients(uniform(w,loss))
            self.assertAlmostEqual(c["acceleration"],w*w/2)
            self.assertAlmostEqual(response(0,c["drive"],c["decay"],50/c["decay"]),w*w)

    def test_transients(self):
        self.assertEqual(response(3.,2.,0.,5.),13.)
        self.assertEqual(response(3.,0.,1.,0.),3.)
        self.assertAlmostEqual(response(0.,2.,1.e-20,5.),10.)
        self.assertAlmostEqual(response(3.,2.,100.,1.e20),.02)
        self.assertAlmostEqual(response(1.,0.,1.,1.),math.exp(-1))
        with self.assertRaises(ValueError):
            response(0.,2.,-1.,1.)
        for w in (0.,0.5,1.,2.):
            for slope in (-1.,0.,1.):
                f = uniform(w,loss=2.,gradient=slope)
                r = list(replay({0:f,1:dict(f,step=1,time_s=1.)},8))[-1]
                target = slope*w/(w+2)*(1-math.exp(-w-2))
                self.assertAlmostEqual(r["theta"],target)
                self.assertEqual(r["theta_density"],r["theta"])
                self.assertLessEqual(abs(r["theta"]),r["theta_bound"])
                self.assertAlmostEqual(r["memory"],math.exp(-w-2))

    def test_variable_gradient(self):
        # dθ/dt = t - θ, θ(0)=0 on [0,1]. Exact θ(1) = 1/e.
        rows = {0:uniform(1.,gradient=0.),1:dict(uniform(1.),step=1,time_s=1.)}
        errors = [abs(list(replay(rows,n))[-1]["theta"]-math.exp(-1)) for n in (8,16,32)]
        for a,b in zip(errors,errors[1:]):
            self.assertGreater(a/b,3.9)
            self.assertLess(a/b,4.1)
        with self.assertRaises(ValueError):
            coefficients(dict(rows[1],flux=0.))
        with self.assertRaises(ValueError):
            list(replay({0:rows[0],2:dict(rows[1],step=2)},1))
