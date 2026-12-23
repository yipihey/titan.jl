"""Independent analytic checks for the central velocity diagnostic."""
import csv
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from graded_force_rate import flux, response, transport_response

DATA = Path(__file__).resolve().parents[1]/"docs/verification/graded-start/quarter/collapse"


class ForceRate(unittest.TestCase):
    def test_infall_turning_points(self):
        with (DATA/"infall.csv").open() as stream:
            samples = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
        with (DATA/"dense_forces.csv").open() as stream:
            dense = {int(r["nz"]):float(r["matched_rate"]) for r in csv.DictReader(stream)
                     if r["log_nH"] == "22"}
        self.assertEqual(len(samples), (29+23+31)*8)
        for face in range(1,9):
            rows = [r for r in samples if r["face"] == face]
            self.assertEqual(len({r["r_cm"] for r in rows}),1)
            for nz in (101,137,209):
                series = [r for r in rows if r["nz"] == nz]
                self.assertLess(series[0]["nH"], 7.5e21)
                self.assertGreater(series[-1]["nH"], 2e22)
                self.assertTrue(all(r["u"] < 0 for r in series))
                pairs = list(zip(series,series[1:]))
                for a,b in pairs:
                    self.assertEqual(b["step"],a["step"]+1)
                    self.assertGreater(b["nH"],a["nH"])
                    self.assertGreater(b["seconds_from_crossing"],a["seconds_from_crossing"])
                (left,right), = [(a,b) for a,b in pairs if a["velocity_rate"]*b["velocity_rate"] < 0]
                self.assertLess(left["velocity_rate"],0)
                peak = min(series,key=lambda r:r["u"])
                self.assertIn(peak,(left,right))
                self.assertTrue(all((b["u"] < a["u"]) == (b["step"] <= peak["step"])
                                    for a,b in pairs))
                if nz == 209:
                    self.assertLess(right["nH"],1e22)
                else:
                    self.assertGreater(left["nH"],1e22)
                if face == 1:
                    (a,b), = [(a,b) for a,b in pairs if a["nH"] < 1e22 <= b["nH"]]
                    w = (1e22-a["nH"])/(b["nH"]-a["nH"])
                    rate = a["velocity_rate"] + w*(b["velocity_rate"]-a["velocity_rate"])
                    self.assertAlmostEqual(rate,dense[nz],places=12)

    def test_reconstruction(self):
        r = [0.,1.,1.3,1.6,2.]
        rho = [10-(a+b)/2 for a,b in zip(r,r[1:])]
        for u in (-1.,1.):
            self.assertAlmostEqual(flux(r,[u]*5,rho,2),4*math.pi*r[2]**2*u*(10-r[2]))

    def test_geometry(self):
        for a,b in ((0.,1.3),(.5,1.14),(.75,1.067),(.99,1.01)):
            expected = 1.5*((1+a**3)*(1-a)+(1+b**3)*(b-1))/(b**3-a**3)
            r = ([0.,a] if a else [0.])+[1.,b,2.]
            self.assertAlmostEqual(transport_response(r,r.index(1.)),expected)
            # Integrate r² P(r) with Simpson panels and the quartic correction.
            def average(x,y):
                h = y-x
                integral = h*(x**4+4*((x+y)/2)**4+y**4)/6-h**5/120
                return 3*integral/(y**3-x**3)
            self.assertAlmostEqual(response(a,1.,b),3*(average(1.,b)-average(a,1.))/(b**3-a**3))

    def test_measured(self):
        self.check_rates("forces.csv", "core.csv")
        self.check_rates("dense_forces.csv", "dense.csv")

    def check_rates(self, forces, states):
        with (DATA/forces).open() as stream:
            rows = list(csv.DictReader(stream))
        with (DATA/states).open() as stream:
            core = list(csv.DictReader(stream))
        for row,ref in zip(rows,core,strict=True):
            for key in ("nz","log_nH","r_cm"):
                self.assertEqual(row[key],ref[key])
            r = {k:float(v) for k,v in row.items()}
            self.assertAlmostEqual(r["velocity_rate"],r["net"]+r["correction"],places=15)
            self.assertAlmostEqual(r["matched_rate"],float(ref["net"])-float(ref["advection"])
                                   +r["matched_transport"],places=15)
            if states == "dense.csv":
                # Check the direction of the measured velocity change independently.
                self.assertGreater(r["velocity_rate"] * r["du_dt"], 0)
                self.assertGreater(r["matched_rate"] * r["du_dt"], 0)
                continue
            # Rounded published maxima, specific to the first 15 brackets.
            self.assertLess(abs(r["velocity_rate"]/r["du_dt"]-1),0.00081)
            self.assertLess(abs(r["mdot"]/r["dm_dt"]-1),0.00119)
            self.assertLess(abs(r["matched_transport"]/r["homologous"]/r["transport_response"]-1),
                            0.000475)

    def test_clock_separation(self):
        bounds = {}
        for states, forces in (("core.csv","forces.csv"), ("dense.csv","dense_forces.csv")):
            with (DATA/states).open() as a, (DATA/forces).open() as b:
                for x,y in zip(csv.DictReader(a), csv.DictReader(b), strict=True):
                    dt = float(y["dt"])
                    self.assertGreater(dt, 0)
                    left = float(x["delay_s"]) - float(x["weight"]) * dt
                    bounds[int(x["log_nH"]), int(x["nz"])] = left, left + dt
        for n in (12,15,17,18,19,20,21,22):
            lo,hi = bounds[n,209]
            a,b = bounds[n,137]
            if n >= 18:
                self.assertLess(hi,a)
            else:
                self.assertLessEqual(max(lo,a), min(hi,b))
