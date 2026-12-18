"""The two energy conventions must agree on the same wide change."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_formation_split import summarize
from compare_projection_window import save


class SplitLedger(unittest.TestCase):
    def setUp(self):
        common = dict(dt_s=1.,accepted_newton=3,gmres=7,transfers=3,rejected_newton=0,rejected_error=0,
                      src_net=0.,native_dE=5.,native_flux=-3.,native=2.,native_gap=-1.,shifted_gap=.25,
                      isotope=0.,outer=1.,outer_abs=2.,mass_gap_g=1.,offset=-1.25,peak_dY=0.,peak_dX=0.,
                      precision=0.,iso_precision=0.,rad_peak=.5,rad_shell=13,rad_group=2)
        self.rows = []
        for name in ("control","split"):
            for step,sign in ((624,1),(625,-1)):
                r = dict(common,path=name,step=step,time_s=1e17,time_lo_s=step-623)
                # Equal wide error from different reference zeros and
                # different rounding of the endpoint gas energies.
                if name=="control":
                    r.update(dE_tot=5.,flux_work=-3.,reported=2.,original=2.,correction=-1.)
                else:
                    r.update(dE_tot=3.,flux_work=-1.,reported=2.,original=.75,correction=.25)
                r["wide"] = 1.
                for key in ("dE_tot","flux_work","original","correction","reported","wide",
                            "native_dE","native_flux","native","native_gap","shifted_gap","mass_gap_g"):
                    r[key] *= sign
                self.rows.append(r)

    def report(self):
        with TemporaryDirectory() as folder:
            p = Path(folder)/"steps.csv"
            save(p,self.rows)
            return list(summarize(p))

    def test_signed_cancellation(self):
        control,split = self.report()
        for arm in (control,split):
            self.assertEqual(arm["wide"],0.)
            self.assertEqual(arm["wide_abs"],2.)
            self.assertEqual(arm["wide_relative"],.125)

    def test_wrong_reconstructed_energy(self):
        self.rows[-1]["native_gap"] *= -1
        with self.assertRaises(ValueError):
            self.report()

    def test_lost_mass_term(self):
        self.rows[-1]["mass_gap_g"] = 0.
        with self.assertRaisesRegex(ValueError,"Missing mass correction"):
            self.report()

    def test_clock_low_word(self):
        self.rows[-1]["time_lo_s"] += 2**-40
        with self.assertRaisesRegex(ValueError,"Unmatched final time"):
            self.report()
