"""Analytic two-shell examples for a fixed Eulerian radiation mesh."""
from pathlib import Path
import math
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_lw_rows import B,C,check_stage,terms,frozen_transport
from check_lw_angular import ratio,chord


class RadiationRows(unittest.TestCase):
    def setUp(self):
        self.old=dict(r=[0.,1.,2.],E_3=[8.,4.],F_3=[0.,0.,0.])
        self.new=dict(self.old,E_3=[2.,2.],F_3=[0.,0.,0.])

    def data(self,mid=None):
        group=[]
        for i in range(2):
            k=i+1
            v=(4*math.pi/3)*(k*k+k*i+i*i)
            a=4*math.pi*k*k
            old=self.old["E_3"][i]
            h=-.5 if i==0 else 0.
            if mid is None:
                energy=1.
                history=old*v
                stage=(old+energy)/2
                weight=.5
            else:
                energy=stage=2.
                history=v+B*(v-old*v)
                weight=1.
            donor=2.5 if mid is None else 2.
            group.append(dict(k=k,dt=1.,theta=weight,volume=v,mass=3.,cs=1.,
                E=energy,old_erg=history,stage_E=stage,area=a,flux=0.,stage_F=0.,
                inner=0.,outer=0.,opacity=0.,emissivity=0.,line_source=0.,
                energy=0.,momentum=-a*h*donor,h=h,tau=0. if i==0 else math.nan,
                tie=1. if i==0 else math.nan))
        return group

    def test_incoming_thin_flux_and_signed_bdf_history(self):
        mid=check_stage(self.data(),self.old,self.new,None,1.,.5)
        self.assertEqual(mid[0]["target"],-1.25)
        raw=self.data(mid)
        self.assertLess(raw[0]["old_erg"],0.)
        check_stage(raw,self.old,self.new,mid,1.,1.)
        for key in ("volume","k","flux","stage_E","old_erg","momentum","outer","dt","area"):
            with self.subTest(key=key),self.assertRaises(ValueError):
                check_stage([raw[0]|{key:raw[0][key]+1},raw[1]],self.old,self.new,mid,1.,1.)

    def test_two_donors_and_signed_solution(self):
        # Unit storage. Both neighboring faces point at the middle shell.
        base=dict(volume=1.,theta=1.,dt=1.,mass=1.,opacity=0.,stage_E=1.,E=1.,
                  energy=0.,outer=0.,inner=0.,area=1.,h=0.,tie=1.)
        rows=[dict(base,h=1/C),dict(base,h=-1/C),dict(base,tie=math.nan)]
        frozen_transport(rows)
        for r,expected in zip(rows,(.5,2.,.5),strict=True):
            self.assertAlmostEqual(r["frozen_stage"],expected)
            self.assertAlmostEqual(r["frozen_end"],expected)
        # A zero-h face removes the original face flux. A partial tie
        # stays fixed. A negative frozen root must remain observable.
        rows=[dict(base,outer=2.,energy=4.),dict(base,inner=2.,energy=-2.,
              theta=.5,tie=.25,h=1/C),dict(base,tie=math.nan)]
        frozen_transport(rows)
        self.assertEqual([r["frozen_end"] for r in rows],[-1.,1.,1.])

    def test_dimensional_energy_balance(self):
        row=dict(volume=2.,mass=3.,dt=4.,cs=2.,energy=.5,E=6.,old_erg=8.,
                 outer=3.,inner=1.,opacity=1/C,stage_E=2.,emissivity=2.,line_source=1.)
        result=terms(row)
        self.assertEqual(result["storage"],1.)
        self.assertEqual(result["divergence"],2.)
        self.assertAlmostEqual(result["absorption"],6.)
        self.assertEqual(result["emission"],6.)
        self.assertEqual(result["line"],2.)
        self.assertAlmostEqual(result["remainder"],-.5)
        self.assertEqual(result["acoustic"],1/6)


class AngularTests(unittest.TestCase):
    def test_uniform_surface(self):
        # Outward intensity 1-exp(-2*tau*mu), no incident intensity.
        tau=1.25
        a=2*tau
        j=1+math.expm1(-a)/a
        h=.5-(1-(1+a)*math.exp(-a))/a**2
        for grid in ([1.],[.25,.5,.75,1.]):
            n=len(grid)
            value=ratio(grid,[tau]*n,[1.]*n,n-1,16)
            self.assertAlmostEqual(value,h/j,places=10)

    def test_interior_chords(self):
        for j in (0,1):
            mu,jac,incident,diff=chord([.25,1.,4.],[.75]*3,[3.]*3,1,j,.375)
            outer=math.sqrt(3+mu*mu)
            self.assertGreater(jac,0.)
            self.assertAlmostEqual(incident,-3*math.expm1(-.75*(outer-mu)))
            self.assertAlmostEqual(incident+diff,-3*math.expm1(-.75*(outer+mu)))

    def test_thin_surface(self):
        # Chord length is proportional to mu. The angular ratio tends
        # to integral(mu^2)/integral(mu), even below unit roundoff.
        self.assertAlmostEqual(ratio([1.],[1e-30],[1.],0,1),2/3)


if __name__=="__main__":
    unittest.main()
