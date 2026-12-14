"""A moving 50% threshold and a fixed gas inventory measure different things."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_molecular_core import extent, fixed_sphere, M_SUN, M_H
from cloud_chemistry import CHANNELS, D0_H2


def gas(zone,density,fraction,rate):
    return dict(step=1,time_s=2.,zone=zone,rho=density,nH_tot=.75*density/M_H,
                xH2=fraction,net=rate,channel_error=0.,dt_over_chem=None,
                **{k:rate if k=="neutral" else 0. for k in CHANNELS})


class MolecularInventory(unittest.TestCase):
    def test_connected(self):
        self.assertEqual(extent([.49,.8]),0)
        self.assertEqual(extent([.5,.5,.49,.9]),2)
        self.assertEqual(extent([.6,.9]),2)

    def test_aperture(self):
        # The outer shell has 7 times the volume and twice the density.
        rows = [gas(1,1.,.8,2.),gas(2,2.,.2,-1.)]
        inner = 4*math.pi/3
        r = fixed_sphere(rows,[0.,1.,2.],[10.,-1.])
        self.assertAlmostEqual(r["gas_msun"]*M_SUN/inner,15.)
        self.assertAlmostEqual(r["h2_msun"]*M_SUN/inner,.75*(.8+14*.2))
        self.assertAlmostEqual(r["mean_xH2"],(.8+14*.2)/15.)
        self.assertAlmostEqual(r["net_molecules_s"]/inner,-5.)
        self.assertAlmostEqual(r["binding_erg_s"]/inner/D0_H2,-5.)
        self.assertAlmostEqual(r["line_loss_erg_s"]/inner,3.)

    def test_invalid(self):
        for rows,r,l in [([gas(1,1.,.5,1.)],[1.,2.],[1.]),
                         ([gas(1,1.,1.1,1.)],[0.,1.],[1.]),
                         ([gas(1,1.,.5,1.)],[0.,1.],[])]:
            with self.assertRaises(ValueError):
                fixed_sphere(rows,r,l)


if __name__=="__main__":
    unittest.main()
