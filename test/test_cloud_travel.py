"""An accelerating face in uniform gas has an analytic transport integral."""
import csv
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_travel import transport
from cloud_parcel_pressure import pressure_share, startup


class Travel(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.faces, self.gas, self.responses = [], [], []
        for n, t in enumerate((5, 6, 9), 1):
            w = 2 * (t - 5)
            self.faces.append(dict(step=n, time_s=t, zone=3, r_cm=1, speed=w,
                                   rho=2, T=3, cp=4, theta=0.25, ell=16,
                                   deficit=0.5, power=4*math.pi*2*w*3))
            for k in (3, 4):
                zone = dict(step=n, zone=k, time_s=t, T_K=3, rho=2)
                self.gas.append(dict(zone, mass_g=128*math.pi, w_outer=w, pressure=99))
                self.responses.append(dict(zone, gas_pressure=4, equilibrium=1.5, delta=3))

    def evaluate(self):
        for key, rows in (("faces", self.faces), ("energy", self.gas), ("response", self.responses)):
            with (self.root / (key + ".csv")).open("w") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
        return list(transport(self.root, 3))

    def test_parcel_pressure(self):
        # Doubling T adds 15 times the initial radiation pressure.
        self.assertEqual(pressure_share(3, 15, 2, 2), 1)
        self.assertEqual(pressure_share(3, 4, 1, 1e-20), 1e-20)
        self.assertLess(pressure_share(3, 4, 1, -0.5), 0)
        with self.assertRaises(ValueError):
            pressure_share(3, 4, 1, -1)

    def test_startup(self):
        self.evaluate()
        first, middle, last = startup(self.root, 3)
        self.assertEqual(first["built_K"], 0)
        self.assertEqual(middle["built_K"], 0.75/8)
        self.assertEqual(last["built_K"], 2*0.75)
        self.assertEqual(last["built_outer"], ((1.5**4)-1)/8)
        # Integrate endpoint powers for the same ramp. No saturation.
        self.assertAlmostEqual(last["built_erg"], (4*2*4)*(4*0.75/8+12*1.5)*math.pi)

    def test_ramp(self):
        first, middle, last = self.evaluate()
        self.assertEqual(first["path_cm"], 0)
        self.assertEqual(middle["path_cm"], 1)
        self.assertEqual(last["path_cm"], 16)
        self.assertEqual(last["path_over_half_ell"], 2)
        self.assertEqual(last["mass_over_inner"], 1)
        self.assertAlmostEqual(last["heat_erg"], 384*math.pi)
        self.assertEqual(last["delta_h_over_trans"], 0.6)
        self.assertEqual(last["radiation_direct"], 0.75)
        self.assertEqual(last["radiation_expansion"], 0.75)
        self.assertEqual(last["radiation_outer"], 0.75)
        self.assertEqual(last["material_remainder"], 1.5)

    def test_outer_only(self):
        for row in self.responses:
            if row["zone"] == 3:
                row["equilibrium"] = 0
        last = self.evaluate()[-1]
        self.assertEqual(last["radiation_outer"], 0.75)
        self.assertEqual(last["material_remainder"], 2.25)

    def test_flux(self):
        self.faces[-1]["power"] *= -1
        with self.assertRaisesRegex(ValueError, "enthalpy flux"):
            self.evaluate()

    def test_clock(self):
        self.responses[1]["time_s"] += 1
        with self.assertRaisesRegex(ValueError, "mismatched parcel"):
            self.evaluate()

    def test_gap(self):
        for rows in (self.faces, self.gas, self.responses):
            rows[:] = [row for row in rows if row["step"] != 2]
        with self.assertRaisesRegex(ValueError, "gap"):
            self.evaluate()


if __name__ == "__main__":
    unittest.main()
