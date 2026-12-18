"""Exact two-shell checks for the checkpoint inventory."""
from fractions import Fraction
import unittest

from cloud_isotopes import MASS_NUMBERS, differences, inventory
from compare_cloud_states import shell_volume


def shell(mass, p, d=0):
    return Fraction(mass), (Fraction(p), 2*Fraction(d)) + (0,)*(len(MASS_NUMBERS)-2)


class InventoryTests(unittest.TestCase):
    def test_moving_inherited_defect(self):
        before = [shell(4, 1), shell(8, 0.75)]
        after = [shell(4, 1), shell(10, 0.75)]
        row = differences(before, after, 2)
        self.assertEqual(row["initial_g"], -2)
        self.assertEqual(row["defect_g"], -0.5)
        self.assertEqual(row["carried_g"], -0.5)
        self.assertEqual(row["implied_inlet_defect"], -0.25)
        self.assertEqual(row["changed_entries"], 0)

    def test_exchange_and_cancellation(self):
        before = [shell(2, 1), shell(2, 1)]
        after = [shell(2, 0.5, 0.25), shell(2, 1)]
        row = differences(before, after, 1)
        self.assertEqual(row["proton_g"], -1)
        self.assertEqual(row["deuterium_g"], 1)
        self.assertEqual(row["defect_g"], 0)
        self.assertEqual(row["changed_entries"], 2)
        row = differences(before, [shell(2, 0.75), shell(2, 1.25)], 1)
        self.assertEqual(row["gross_g"], 1)
        self.assertEqual(row["defect_g"], 0)

    def test_low_word(self):
        y = [1.] + [0.]*(len(MASS_NUMBERS)-1)
        state = dict(r=[0.,1.], rho=[1.], Y_nuc=y)
        state.update({f"Y_nuc_{i}":[v] for i,v in enumerate(y,1)})
        mass = inventory(state)[0][0]
        self.assertEqual(mass, Fraction(shell_volume(0.,1.)))
        state["rho_lo"] = [2.**-60]
        self.assertEqual(inventory(state)[0][0]-mass, mass/2**60)
        state["Y_nuc_1"] = [-1.]
        with self.assertRaises(ValueError):
            inventory(state)


if __name__ == "__main__":
    unittest.main()
