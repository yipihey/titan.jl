import math
import unittest

from check_continuum_stage import C, check_term


class ContinuumResponse(unittest.TestCase):
    def record(self,energy=1.,prior=1.,theta=.5,residual=0.,g=4):
        slope = 1. + theta*C
        mean = theta*energy+(1-theta)*prior
        root = energy-residual/slope
        return dict(g=g,theta=theta,dt=1.,volume=1.,dm=1.,opacity=1.,
                    emiss=C,energy=energy,prior=prior,mean=mean,line=0.,
                    residual=residual,slope=slope,continuum=C*(mean-1.),
                    trial=root if root>0 and g>1 else energy)

    def test_half_spacing_survives(self):
        # The mean rounds to 1. Its low part supplies the entire net heating.
        row = self.record(energy=math.nextafter(1.,2.))
        self.assertEqual(row["mean"],1.)
        with self.assertRaises(ValueError):
            check_term(row)
        row["continuum"]=C*2.**-53
        self.assertEqual(check_term(row)["shift"],0.)

    def test_spacing_at_power_of_two(self):
        # Adjacent spacings differ by two at an exact power of two.
        for direction in (0.,2.):
            delta=math.nextafter(1.,direction)-1.
            r=self.record(residual=-(1.+C)*delta,theta=1.)
            self.assertEqual(check_term(r)["spacings"],math.copysign(1.,delta))

    def test_proposal_is_not_a_clamp(self):
        for row in (self.record(residual=2*C),self.record(residual=1.,g=1)):
            self.assertEqual(row["trial"],row["energy"])
            check_term(row)
            with self.assertRaises(ValueError):
                check_term(dict(row,trial=0.))

    def test_reject_changed_inputs(self):
        for key,value in (("mean",2.),("slope",1.),("theta",.25),("opacity",math.nan)):
            with self.subTest(key=key),self.assertRaises(ValueError):
                check_term(dict(self.record(),**{key:value}))


if __name__=="__main__":
    unittest.main()
