import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from hd_partition import DELTA_K, M_D, M_H, evaluate, ratios


class ExchangeTest(unittest.TestCase):
    def test_thermal_weights(self):
        # Synthetic molecular tables whose ratio exactly cancels
        # the H/D atomic nuclear-spin ratio.
        binding, eos, thermal = ratios({"hd":[None,6,12],"h2":[None,4,8]}, 1.5)
        self.assertAlmostEqual(thermal/eos, 1)
        self.assertAlmostEqual(math.log(binding)*1.5, DELTA_K)
        self.assertAlmostEqual((eos/binding)**(2/3), 0.5 + M_H/(2*M_D))

    def test_published_grid(self):
        table = [None, 6, 8, 9]
        self.assertEqual(evaluate(table, 1), 6)
        self.assertEqual(evaluate(table, 2.25), 8.25)
        self.assertEqual(evaluate(table, 3), 9)
        for value in (0, 3.1, math.nan):
            with self.assertRaises(ValueError):
                evaluate(table, value)
