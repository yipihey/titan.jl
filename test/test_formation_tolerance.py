"""Energy accounting with and without combined thermal rows."""
import unittest

from check_formation_tolerance import thermal


class ThermalRows(unittest.TestCase):
    def setUp(self):
        self.cell = dict(combined=0,seconds=2.,acoustic=1e7,actual=-.5,loss=2.,radiation=3.,gross=7.)
        self.held = dict(loss=2.,residual=-.5)

    def test_total_does_not_depend_on_row_representation(self):
        a = thermal(self.cell,self.held,1e-6)
        self.cell.update(combined=1,actual=1.)
        self.held["residual"] += 1.5
        b = thermal(self.cell,self.held,1e-6)
        for rows in (a,b):
            self.assertEqual(rows["actual"]+rows["separate"],2.)
            self.assertEqual(rows["gas"],-1.)
            self.assertEqual(rows["relative"],1e-7)
        self.assertEqual(b["separate"],0.)
        self.assertEqual(a["combined"],0.)

    def test_misweighted_line(self):
        self.held["loss"] *= 2
        with self.assertRaises(ValueError):
            thermal(self.cell,self.held,1e-6)

    def test_check_gas_after_removing_radiation(self):
        self.cell.update(combined=1,radiation=1.,actual=0.)
        self.held["residual"] = 0.
        with self.assertRaisesRegex(ValueError,"Unclosed gas"):
            thermal(self.cell,self.held,1e-8)
