"""Guard the numerical LW diagnostic and the strict default temperature range."""
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_lw_dose import measure, response, screen
from check_lw_limits import endpoint_sensitivity


def state(energy):
    cfg=dict(radiation=dict(edges_ev=[.7551,11.2,13.58993546844375,24.5873888,54.417765]))
    data=dict(r=list(range(101)),T=[100.]*100,E_3=[energy]*100,rho=[1e-22]*100,
              Y_nuc_1=[.75]*100,Y_nuc_2=[0.]*100,x_chem_2=[.1]*100)
    return SimpleNamespace(config=cfg,state=data)


class Dose(unittest.TestCase):
    def test_separate_energy_and_molecular_response(self):
        snap=state(1.e-14)
        for g in (1,2,4,5,6):
            snap.state[f"E_{g}"]=[1.e-14]*100
        snap.state["T"][0]=10001.
        snap.state["E_3"][0]=1.e-12
        snap.state["x_chem_2"][0]=.01
        first=endpoint_sensitivity(snap,1.)
        self.assertEqual(first["share_zone"],1)
        self.assertAlmostEqual(first["max_share"],100/105)
        self.assertGreater(first["absolute_xH2"],first["fit_absolute"])
        self.assertEqual(first["absolute_K"],10001.)
        self.assertEqual(first["absolute_xH2"],.01*first["exposure"])
        second=endpoint_sensitivity(snap,2.)
        self.assertEqual(second["absolute_xH2"],2*first["absolute_xH2"])
        self.assertEqual(second["max_share"],first["max_share"])

    def test_extrapolation_visible(self):
        a,b=state(1.),state(1.)
        b.state["T"][0]=10001.
        with self.assertRaises(AssertionError):
            response(b)
        b.state["E_3"][0]=100.
        result=measure(1,1.,a,b)
        self.assertEqual(result["hot"],1)
        self.assertGreater(result["peak"],result["in_range"])
        self.assertEqual(result["zone"],1)

    def test_onset_and_decay(self):
        dark,bright=state(0.),state(1e-14)
        dt=1e5
        peak=max(response(bright))*dt*1e-14
        for first,last in ((dark,bright),(bright,dark)):
            m=measure(1,dt,first,last)
            for key in ("peak","held"):
                self.assertAlmostEqual(m[key]/peak,1.)
            self.assertAlmostEqual(m["trapezoid"]/peak,.5)
        self.assertEqual(measure(1,dt,bright,bright)["held"],0.)

    def test_distinct_comparisons(self):
        tol=dict(newton_tol=1e-6,h2_coupling_tol=1e-6)
        step=dict(step=1,dt=1.,held=0.,hot=0)
        flux=dict(step=1,dt=1.,thermal=0.,momentum=0.)
        def flag(s,f):
            return next(screen([s],[f],tol))["exceeds_scale"]
        self.assertEqual(flag(step,flux),0)
        self.assertEqual(flag(dict(step,held=2e-6),flux),1)
        for field in ("thermal","momentum"):
            self.assertEqual(flag(step,dict(flux,**{field:2e-6})),1)
        with self.assertRaises(AssertionError):
            flag(step,dict(flux,dt=2.))
        with self.assertRaises(AssertionError):
            flag(step,dict(flux,thermal=float("nan")))


if __name__=="__main__":
    unittest.main()
