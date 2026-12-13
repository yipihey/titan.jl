"""Verify Run 46 heat transport against the saved checkpoint diagnostics."""
import csv
import hashlib
import math
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from cloud_face import SIGMA

DATA = ROOT/"docs/verification/h2/exchange/cia/centre"


def rows(name):
    with (DATA/name).open() as f:
        return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]


class CentreResponse(unittest.TestCase):
    def test_terms_and_export(self):
        energy = rows("energy.csv")[::3]
        faces = rows("faces.csv")[::2]
        power = rows("power.csv")
        flow = rows("flow.csv")
        for step,e,f,p,v in zip(range(256,334),energy,faces,power,flow,strict=True):
            for row in (e,f,p,v):
                self.assertEqual(row["step"],step)
                self.assertEqual(row["time_s"],e["time_s"])
            self.assertEqual(e["zone"],1)
            self.assertEqual(f["zone"],1)
            self.assertEqual(f["flux"],p["replay_flux"])
            self.assertLessEqual(abs(f["power"]-p["power_erg_s"]),p["error_erg_s"])
            self.assertEqual(e["T_K"],v["T1_K"])
            self.assertEqual(f["speed"],e["w_outer"])
            # Eliminate a and U analytically. The loss contains no explicit
            # c_P. Scale by gross terms to allow cancellation in the net.
            tau,w = e["tau_blob"],f["speed"]
            drive = 0.75*f["rho"]*f["T"]*f["cp"]*w*f["sup"]
            loss = 32*SIGMA*f["T"]**4*tau*w*w/(f["g"]*f["delta"]*f["ell"]*(1+tau*tau/3))
            gap = math.fsum([drive,-loss,-f["flux"]])
            self.assertLessEqual(abs(gap),32*math.ulp(abs(drive)+abs(loss)))
        self.assertEqual([r["step"] for r in faces if abs(r["deficit"])>=1],[333])
        self.assertTrue(all(abs(r["theta"])<1 for r in faces))
        self.assertGreater(f["gas_power"]/f["power"],5e5)

    def test_isobaric_derivatives(self):
        states = rows("response.csv")
        self.assertEqual(len(states),78*3)
        for state in states:
            for k in ("cp","delta","gas_cp","gas_delta"):
                # One significant decimal decade above the measured error.
                self.assertTrue(math.isclose(state[k],state["check_"+k],rel_tol=1e-12))

    def test_shorter_ir_prefix(self):
        pins = (DATA/"fit/prefix.sha256").read_bytes().splitlines(keepends=True)
        self.assertEqual(len(pins),4+334)
        self.assertTrue(pins[-3].endswith(b"ck_000000331.h5\n"))
        digest = hashlib.sha256(b"".join(pins[:-2])).hexdigest()
        with (DATA/"ir-audit.csv").open() as stream:
            for i,a,b in zip(range(256,332),csv.DictReader(stream),rows("ir.csv"),strict=True):
                self.assertEqual(i,b["step"])
                self.assertEqual(int(a["step"]),i)
                self.assertEqual(a["prefix_sha256"],digest)
                self.assertEqual(float(a["evolved_over_replay"]),b["evolved2"]/(b["bath"]+b["excess2"]))
