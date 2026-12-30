import unittest
from pathlib import Path

from check_pressure_wave import check_parts
from compare import rows


class PressureWave(unittest.TestCase):
    def test_arithmetic(self):
        root = Path(__file__).parent
        raw = list(rows(root/"pressure_wave.csv"))
        ratios = list(rows(root/"pressure_gravity.csv"))
        self.assertEqual(len(raw),30)
        for p,r in zip(raw,ratios,strict=True):
            check_parts(p)
            self.assertEqual((p["step"],p["k"]),(r["step"],r["shell"]))
            for key in ("stored","wide","with_density_tail","rho_spacing","T_spacing"):
                self.assertEqual(float(p[key])/float(r["gravity_units"]),float(r[key]))
        with self.assertRaisesRegex(ValueError,"quantization"):
            check_parts(dict(raw[0],stored=1))
        with self.assertRaisesRegex(ValueError,"decomposition"):
            check_parts(dict(raw[0],chemistry=1))
