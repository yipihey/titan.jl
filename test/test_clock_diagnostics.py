"""Analytic checks of physical-clock diagnostics independent of the archive."""
import math
import unittest

from check_ion_clock import controls
from check_ion_dynamics import tractions
from report_ion_clock import quantiles
from report_ion_mesh import bracket_rms


class ClockTests(unittest.TestCase):
    hydro=dict(cqvis=1.,cq2=1.,av_zone=1.)

    def test_bracket_pairs(self):
        # Keep time samples together across the grid, even when different
        # faces have their minimum discrepancy at different samples.
        rows=[[0.,5.,1.,4.],[5.,0.,1.,3.]]
        self.assertEqual(bracket_rms(rows),
                         dict(after=math.sqrt(12.5),smallest=1.,largest=math.sqrt(12.5)))

    def test_surface_compression(self):
        # Unit density and pressure. In the surface shell from 1 to 2,
        # divergence is -12/7, shear -3/4 and surface force 16 pi * 9/7.
        old=[dict(r=r,u=u,rho=1.,pressure=1.,T=1.) for r,u in [(1.,0.),(2.,-1.)]]
        trial=[dict(a,dv=0.,heat=0.) for a in old]
        (rate,k),_=controls(old,trial,[4*math.pi/3,28*math.pi/3],self.hydro)
        self.assertEqual(k,2)
        self.assertAlmostEqual(rate,12/7+108/49)
        _,internal,_,_=tractions(self.hydro,1.,2.,0.,-1.,1.,outer=False)
        self.assertAlmostEqual(internal,4*math.pi*1.5**3*(9/7)/2)

    def test_homologous(self):
        for l in (0.,1.):
            lo,hi,div,shear=tractions(self.hydro,l,2.,-l,-2.,1.,outer=False)
            self.assertEqual((lo,hi,shear),(0.,0.,0.))
            self.assertAlmostEqual(div,-3.)

    def test_heating_brackets(self):
        def timing(*heat):
            return quantiles([dict(time=t) for t in (1.,3.,7.)],[dict(viscosity=q) for q in heat])
        self.assertTrue(all(v is None for v in timing(0.,0.,0.).values()))
        self.assertEqual(timing(1.,4.,5.),
                         dict(t10_lo=0.,t10_hi=1.,t50_lo=1.,t50_hi=3.,t90_lo=3.,t90_hi=7.))


if __name__=="__main__":
    unittest.main()
