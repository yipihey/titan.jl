"""Limits for the resolved central sphere and its moving outer face."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ir_balance import C_LIGHT, measure


class Sphere(unittest.TestCase):
    def setUp(self):
        self.row = dict(step=1, time_s=1., time_lo_s=0., r=6., B=8.,
                        continuum=0., group_lines=1./C_LIGHT, absorb=0.,
                        evolved=8., hd_emit=1./C_LIGHT, hd_absorb=0., v=-1.)
        self.state = dict(r=[0.,6.], u=[0.,-1.], F_1=[0.,4.],
                          E_1=[8.,6.], T=[300.,299.], x_chem_6=[.02,.01])

    def test_transparent_balance(self):
        # q=1, F=q*r/3=2 plus the incident dipole at the moving face.
        result = measure(self.row,self.state,2.)
        self.assertAlmostEqual(result["hd_source"],1.)
        self.assertAlmostEqual(result["div_over_source"],1.)
        self.assertAlmostEqual(result["storage_per_bath_s"],0.)
        self.assertEqual(result["excess2"],-.25)

    def test_bath_only(self):
        self.row.update(group_lines=0.,hd_emit=0.)
        self.state["F_1"][1] = 2.
        result = measure(self.row,self.state,2.)
        self.assertIsNone(result["div_over_source"])
        self.assertEqual(result["storage_per_bath_s"],0.)

    def test_heating(self):
        self.row.update(group_lines=-1./C_LIGHT, hd_emit=0.,
                        hd_absorb=1./(8*C_LIGHT))
        self.assertAlmostEqual(measure(self.row,self.state,2.)["div_over_source"],-1.)

    def test_inner_boundary(self):
        for key in ("r","u","F_1"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                measure(self.row, dict(self.state, **{key:[1.,2.]}), 2.)
