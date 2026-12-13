"""Check the recorded 20,000 solar mass red startup sensitivities."""
import csv
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1] / "docs/verification/red"


def rows(name):
    with (ROOT/name).open() as f:
        return [{k: float(v) if v else None for k,v in row.items()} for row in csv.DictReader(f)]


class RedInitial(unittest.TestCase):
    def test_offline_mass_and_pressure(self):
        p, density, forces = map(rows, ("pressure.csv","panel.csv","forces.csv"))
        self.assertEqual(len(p),200)
        self.assertEqual(len(density),len(p))
        self.assertEqual(len(forces),len(p))
        total=math.fsum(r["dm_msun"] for r in p)
        ratio=total/density[-1]["panel_a_enclosed_solar"]
        self.assertAlmostEqual(total,20000)
        for i,(row,d,face) in enumerate(zip(p,density,forces),1):
            self.assertEqual(row["shell"],i)
            self.assertEqual(face["face"],i)
            self.assertEqual(d["shell"],i)
            self.assertEqual(row["rho"],d["initial_rho"])
            self.assertLess(face["u_cm_s"],0)
            self.assertAlmostEqual(row["rho_normalized"]/d["panel_a_rho"],ratio)
        # Roundoff allowance for volumes, densities, and the original
        # pressure projection's 32-epsilon stopping rule.
        for name,pressure in (("fit_rho","p_fit"),("rho_normalized","p_normalized")):
            mass=math.fsum(r["dm_msun"]*r[name]/r["rho"] for r in p)
            self.assertLessEqual(abs(mass-total),32*math.ulp(total))
            for a,b in zip(p,p[1:]):
                self.assertLessEqual(b[pressure]-a[pressure],32*math.ulp(a[pressure]))
        self.assertGreater(max(b["p"]/a["p"] for a,b in zip(p,p[1:])),1.24)
        self.assertGreater(max(b["fit_rho"]/a["fit_rho"] for a,b in zip(p,p[1:])),1.005)
        self.assertLess(forces[131]["support"],-44)
        self.assertLess(density[132]["panel_a_over_previous"],1)


if __name__=="__main__":
    unittest.main()
