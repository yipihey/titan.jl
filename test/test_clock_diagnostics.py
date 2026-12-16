"""Analytic checks of physical-clock diagnostics independent of the archive."""
import math
import unittest

from check_ion_clock import controls
from check_ion_dynamics import tractions
from report_ion_clock import quantiles
from report_ion_mesh import bracket_rms, parent_values
from ion_mesh_work import flux, interval
from ion_mesh_deposition import distribution


class ClockTests(unittest.TestCase):
    hydro=dict(cqvis=1.,cq2=1.,av_zone=1.)

    def test_graded_intervals(self):
        cells=[dict(mass=i,r=i,u=i,pressure=i,rho=1.,T=i,h2=0.) for i in range(1,210)]
        rows=list(parent_values(cells,8,graded=True))
        self.assertEqual([r["mass"] for r in rows[7:11]],[8,10,14,22])
        self.assertEqual(rows[9]["T"],12.5)
        self.assertEqual(rows[24]["mass"],134)
        self.assertEqual(rows[-1]["mass"],209)

    def test_deposition_brackets(self):
        self.assertIsNone(distribution([(1,4,0.)])["m50_lo"])
        # Median at the shared edge belongs to the first bin reaching it.
        d=distribution([(1,4,5.),(4,5,0.),(5,9,5.)])
        self.assertEqual((d["total"],d["m50_lo"],d["m50_hi"],d["m90_lo"]),(10.,1,4,5))

    def test_interface_power(self):
        # Face speed 2 over a unit step. Tractions 7 and 3 act on
        # half of each adjacent mass (1 and 3), so acceleration is 1.
        # The inner shell loses 14 to work, gains 2 kinetic, net -12.
        self.assertEqual(flux(7.,3.,2.,6.,2.),12.)
        self.assertEqual(flux(3.,7.,6.,2.,-2.),-12.)
        self.assertEqual(flux(7.,7.,1.,6.,0.),0.)
        still=dict(pressure=0.,stress=0.,kinetic=0.,gravity=0.,radiation=0.,scale=0.)
        faces=[still,dict(still,pressure=12.,kinetic=1.),still]
        zero=dict(viscosity=0.,line=0.,error=0.,**{f"group{g}":0. for g in range(1,7)})
        gains=[dict(zero,compression=q,stored=q) for q in (-7.,1.)]
        for i,j in ((0,1),(1,2),(0,2)):
            terms,_=interval(faces,gains,[2.,6.],i,j)
            self.assertEqual(terms["mechanical_error"],0.)
            self.assertEqual(terms["kinetic"],1.)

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
