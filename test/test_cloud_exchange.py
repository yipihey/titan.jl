"""Regression checks for the offline cloud energy monitor."""
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cloud_exchange as audit


class RecordedExchange(unittest.TestCase):
    def test_saved_endpoints(self):
        data = Path(__file__).resolve().parents[1] / "docs/verification/h2/exchange"
        for ref,report,steps in (
            (data/"reference",data/"exchange.csv",list(range(222))),
            (data/"cia/z19",data/"cia/z19.csv",[0,230,255]),
            (data/"../../red/density/matched/fit",data/"cia/red.csv",[0,25,26,27]),
        ):
            states = list(audit.rows(ref/"diagnostics.csv"))
            history = list(audit.energy_history(ref))
            self.assertEqual(len(history),steps[-1])
            for i,t,energy in history:
                self.assertEqual(float(states[i]["time_s"]),t)
            for i,row in zip(steps,audit.rows(report),strict=True):
                state = states[i]
                self.assertEqual(float(state["step"]),i)
                self.assertEqual(int(row["step"]),i)
                for key,column in (("time_s","time_s"),("T1_K","T_c"),("escaped_erg_s","h2_escape")):
                    self.assertEqual(float(row[key]),float(state[column]))
                self.assertEqual(float(row["max_population_change"]),0.)
                self.assertNotEqual(float(row["analytic_control_erg_s"]),0.)
                self.assertTrue(all(math.isfinite(float(x)) for x in row.values()))


class CloudExchange(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        (self.root / "solver.csv").write_text("step,time_s,dt_s,mode\n1,2,2,trbdf2\n")
        (self.root / "h2_stages.csv").write_text(
            "step,stage,held_erg_s,escaped_erg_s\n1,midpoint,3,4\n1,endpoint,1,-1\n")
        self.budget = self.root / "conservation.csv"
        self.budget.write_text("step,h2_held_erg,h2_escaped_erg\n"
                               f"1,{2+2*math.sqrt(2)},{5*math.sqrt(2)-2}\n")
        self.faces = self.root / "faces.csv"
        self.faces.write_text(
            "step,time_s,zone,speed,r_cm,flux,theta,T,deficit,eq_inner,eq_outer,"
            "gas_inner,gas_outer,T_inner,T_outer\n"
            "1,2,1,-1e-15,1,1e-15,0,1,0,3,3,1,1,1,1\n"
            "1,2,2,2,2,-1,1,1,-3,3,6,1,1,1,1\n")

    def evaluate(self):
        fields = dict(cv_w=[0,0,1],cv_PtP=[0,0,0],cv_heat=[0,-1,1],cv_Q=[1,-1,0])
        with patch.object(audit, "saved_frames", return_value=[(1,2.,fields)]):
            return list(audit.monitor(self.root,self.root,self.faces))[0]

    def test_signed_stages_and_speed_constraint(self):
        row = self.evaluate()
        self.assertEqual(row["negative_faces"], 1)
        self.assertEqual(row["active_faces"], 1)
        self.assertEqual(row["peak_face"], 2)
        self.assertEqual(row["max_warm_pressure_share"], 30.)
        self.assertEqual(row["max_abs_conv_erg_s"], 16*math.pi)
        self.assertEqual(row["sum_abs_turb_erg_s"], 2.)

    def test_reject_repeated_escape(self):
        self.budget.write_text("step,h2_held_erg,h2_escaped_erg\n"
                               f"1,{2+2*math.sqrt(2)},{2*(5*math.sqrt(2)-2)}\n")
        with self.assertRaisesRegex(ValueError,"Stage energy mismatch"):
            self.evaluate()

    def test_reject_misplaced_face(self):
        self.faces.write_text(self.faces.read_text().replace("1,2,2,2,", "1,2,1,2,"))
        with self.assertRaisesRegex(ValueError,"Inconsistent face"):
            self.evaluate()
