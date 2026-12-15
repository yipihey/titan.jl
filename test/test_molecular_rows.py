"""Independent closure fixtures, including changing masses and flow reversals."""
import math
import unittest
from check_molecular_rows import B,face_values,masses,validate_stage,totals,exchange_projection


class MolecularTest(unittest.TestCase):
    def test_exchange_units(self):
        h=dict(step=1,bins=1,shell=1,species="h2",residual=-2*2.527e-5)
        d=dict(h,species="hd",residual=1.)
        result,=exchange_projection([h,d])
        self.assertEqual(result["peak_combined"],0.)
        with self.assertRaises(ValueError):
            list(exchange_projection([h,dict(d,shell=2)]))

    def test_reconstruction(self):
        r=[0.,1.,2.,3.,4.]
        self.assertEqual(face_values([1.,2.,3.,4.],r,[1.,1.,-1.,-1.]),[1.,2.5,4.,4.])
        self.assertEqual(face_values([1.,2.,3.,4.],r,[-1.,-1.,1.,1.]),[1.5,2.5,3.5,4.])
        self.assertEqual(face_values([1.,2.,1.,1.],r,[-1.,1.,1.,1.]),[2.,2.,1.,1.])
        with self.assertRaises(ValueError):
            face_values([0.,1.],[0.,1.,1.],[1.,1.])

    def test_signed_bdf(self):
        def state(x):
            return dict(r=[0.,1.],rho=[3/(4*math.pi)],x_chem_2=[x],x_chem_6=[x])
        first,mid,end=map(state,[.75,.05,.1])
        mass,=masses(first)
        old=mass*.05+B*(mass*.05-mass*.75)
        self.assertLess(old,0)
        data=dict(k=1,mass=mass,stage_mass=mass,flow=0.,mix=0.,theta=1.,dt=1.,
                  mass_row=0.,h2=.1,hd=.1,h2_rate=0.,hd_rate=0.,
                  h2_row=mass*.1-old,hd_row=mass*.1-old)
        validate_stage([data],first,end,mid,1.)
        for key in ("hd","mass","mass_row","h2_rate","stage_mass","hd_row","mix","theta","flow","dt"):
            with self.subTest(key=key),self.assertRaises(ValueError):
                validate_stage([data|{key:-1.}],first,end,mid,1.)

    def test_fraction_dilution(self):
        # Two grams initially, one extra gram with zero tracer.
        first=dict(r=[0.,1.],rho=[6/(4*math.pi)],x_chem_2=[.75],x_chem_6=[.75])
        end=dict(first,rho=[9/(4*math.pi)],x_chem_2=[.5],x_chem_6=[.5])
        row=dict(flow=-1.,mass_row=0.,mass=3.,dt=1.,h2_adv=0.,h2_mix=0.,h2_chem=0.,
                 h2_row=0.,hd_adv=0.,hd_mix=0.,hd_chem=0.,hd_row=0.)
        for result in totals(first,end,[(1.,[row])]):
            self.assertAlmostEqual(result["change"],-.25)
            self.assertAlmostEqual(result["advection"],-.25)
            self.assertAlmostEqual(result["gap"],0.)
        row["hd_chem"]=1.
        with self.assertRaises(ValueError):
            list(totals(first,end,[(1.,[row])]))


if __name__=="__main__":
    unittest.main()
