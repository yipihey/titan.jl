"""The two gas formulations must give the same signed thermal balance."""
import math
import unittest

from check_envelope_energy import in_both_references, passive_storage, shell_terms


class Envelope(unittest.TestCase):
    def test_uniform_isotope_storage(self):
        self.assertEqual(passive_storage(1.,1.,1.,4.,0.75),dict(tr=0.,bdf=0.,history=0.))
        # Multiplication rounds 0.75 times nextfloat(1) up by two ulps
        # although the true storage change is only one and a half.
        r=passive_storage(1.,math.nextafter(1.,2.),1.,1.,0.75)
        self.assertAlmostEqual(r["tr"],0.5)

    def test_reference_accounts_for_inflow(self):
        # Stored mass increases by 3 g and mass flux supplies 2 g. A
        # +4 erg/g shift changes the imbalance by 4 erg, not 12 erg.
        self.assertEqual(in_both_references(5.,3.-2.,-4.,False),(5.,9.))
        self.assertEqual(in_both_references(9.,3.-2.,-4.,True),(5.,9.))
        self.assertEqual(in_both_references(5.,0.,-4.,True),(5.,5.))

    def test_energy_partition(self):
        # A gas loss of 5 and a radiation gain of 3 leave 2 in a combined row.
        state=dict(rho=2.,volume=3.,mass=6.,T=4.,cs=1.,e=-4.,mass_rate=-0.25)
        rad=[-2.,0.,1.,-2.,0.,0.]
        for temperature,combined in ((2.,1),(5.,0)):
            r=shell_terms(dict(state,temperature=temperature,combined=combined),rad,0.5)
            self.assertEqual((r["thermal"],r["gas"],r["rad"]),(1.,2.5,-1.5))
            self.assertEqual((r["mass_gap"],r["mass_energy"]),(-0.125,0.5))
            self.assertEqual(r["internal_spacing"],6.*math.ulp(-4.))
            self.assertEqual(r["density_spacing"],12.*math.ulp(2.))
        for invalid in (dict(combined=2),dict(mass=2.),dict(temperature=float("nan"))):
            r=dict(state,temperature=5.,combined=0)
            self.assertRaises(ValueError,shell_terms,r|invalid,rad,0.5)

    def test_combined_row_avoids_cancellation(self):
        row=dict(rho=1.,volume=1.,mass=1.,T=1.,cs=1.,e=1.,mass_rate=0.,
                 temperature=1.,combined=1)
        terms=shell_terms(row,[1e20,0.,0.,0.,0.,0.],1.)
        self.assertEqual(terms["gas"]+terms["rad"],0.)
        self.assertEqual(terms["thermal"],1.)


if __name__=="__main__":
    unittest.main()
