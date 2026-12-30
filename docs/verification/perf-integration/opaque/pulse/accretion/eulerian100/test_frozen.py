"""Independent checks of recorded stationary-material IR sweeps."""
import math
import unittest
from pathlib import Path
from compare import rows

ROOT = Path(__file__).parent/"frozen"


class FrozenIR(unittest.TestCase):
    def test_curvature(self):
        gamma = 2-math.sqrt(2)
        checks = {float(r["dt_s"]):r for r in rows(ROOT.parent/"precursor/onset/errors.csv")
                  if r["i"]=="1"}
        for tag in ("base","full"):
            data = list(rows(ROOT/tag/"response.csv"))
            self.assertEqual(len(data),6*len(checks))
            for r in data:
                ref = checks[float(r["dt"])]
                self.assertEqual(r["k"],ref["k"])
                self.assertGreater(float(r["minI"]),0)
                self.assertAlmostEqual(float(r["full"]),float(ref["value"]),places=9)
                a,b,c = (math.log(float(r[key])+float(ref["scale"]))
                         for key in ("before","mid_fixed","last_fixed"))
                score = abs(b-((1-gamma)*a+gamma*c))*float(ref["weight"])/(3*gamma*float(ref["rtol"]))
                self.assertAlmostEqual(score,float(r["fixed"]),places=9)
                if tag=="base" and r["stream"]==r["reconstruct"]=="true":
                    self.assertEqual(score<=float(ref["limit"]),ref["accepted"]=="true")

    def test_flux_correction(self):
        for tag in ("base","full"):
            for file in ("match.csv","settled.csv"):
                data = list(rows(ROOT/tag/file))
                for a,b in zip(data,data[1:]):
                    if a["k"]=="134":
                        continue
                    self.assertEqual(int(a["k"])+1,int(b["k"]))
                    expected = float(a["lab"])-float(a["after"])-float(a["assigned"])
                    self.assertAlmostEqual(expected,float(a["unused"]),places=10)
                    # Remove the change at the outer face from the unused
                    # incident luminosity to recover the cell's energy shift.
                    net = expected-(float(b["lab"])-float(b["after"]))
                    shift = net*3.828e33/2.99792458e10/float(a["volume"])/(float(a["chi"])+float(a["invh"]))
                    self.assertAlmostEqual(shift,float(a["shift"]),places=11)

    def test_partition(self):
        for tag in ("base","full"):
            for stream in ("true","false"):
                data = [r for r in rows(ROOT/tag/"partition.csv") if r["stream"]==stream]
                self.assertEqual([int(r["n"]) for r in data],[2**i for i in range(13)])
                for r in data:
                    self.assertEqual(float(r["dt"])*int(r["n"]),5182.14917544759)
                    self.assertGreater(float(r["minI"]),0)
                    self.assertTrue(all(math.isfinite(float(v)) for k,v in r.items() if k!="stream"))
