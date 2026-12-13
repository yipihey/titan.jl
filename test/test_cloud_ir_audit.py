"""Checks on archived angular sweeps. No local run directory is required."""
import csv
import hashlib
import math
from pathlib import Path
import tomllib
import unittest
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ir_audit import audit, attach_storage

DOC = Path(__file__).resolve().parents[1]/"docs/verification"
CONTROL = DOC/"continuum/angular/coupled"
RAYS = DOC/"red/density/settling/rays"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class IRHistory(unittest.TestCase):
    def test_verified_continuation(self):
        parent = CONTROL.parent/"transient"
        child = CONTROL.parent/"continued/ir"
        rows = list(audit(child,child,False,parent=parent))
        attach_storage(rows,child/"storage.csv")
        self.assertEqual([r["step"] for r in rows],list(range(1,63)))
        original = read(parent/"ir-audit.csv")
        self.assertEqual(len(original),27)
        for before,after in zip(original,rows[:27],strict=True):
            self.assertNotEqual(before["prefix_sha256"],after["prefix_sha256"])
            for name,val in before.items():
                if name!="prefix_sha256":
                    self.assertEqual(float(val),float(after[name]))
        with self.assertRaisesRegex(ValueError,"Mismatched"):
            list(audit(child,child,False))
        with self.assertRaisesRegex(ValueError,"initial IR bath"):
            attach_storage(rows,parent/"storage.csv")

    def test_archived_sweeps(self):
        for root,name,prefix,count in ((RAYS,"red",RAYS/"fit",88),
                                       (RAYS,"z19",RAYS/"cloud",365),
                                       (CONTROL,"ir",CONTROL,27)):
            digest = hashlib.sha256((prefix/"prefix.sha256").read_bytes()).hexdigest()
            audit = read(root/(name+"-audit.csv"))
            self.assertEqual(len(audit),count)
            records = zip(audit,read(root/(name+".csv")),read(prefix/"solver.csv"),strict=True)
            for i,(row,base,clock) in enumerate(records,1):
                self.assertEqual(row["prefix_sha256"],digest)
                self.assertEqual(int(row["step"]),i)
                self.assertEqual(row["step"],base["step"])
                for key in ("step","time_s","time_lo_s","dt_s"):
                    self.assertEqual(float(row[key]),float(clock[key]))
                x = {k:float(v) for k,v in base.items()}
                self.assertTrue(all(map(math.isfinite,x.values())))
                self.assertEqual(x["time"],float(row["time_s"]))
                self.assertEqual(x["time_lo_s"],float(row["time_lo_s"]))
                self.assertEqual(x["dt"],float(row["dt_s"]))
                self.assertEqual(x["excess2"]/x["bath"],float(row["excess_over_bath"]))
                self.assertEqual(x["evolved2"]/(x["bath"]+x["excess2"]),float(row["evolved_over_replay"]))
                excess = x["evolved2"]-x["bath"]
                self.assertEqual(excess/x["bath"],float(row["solver_excess"]))
                self.assertEqual((excess-x["excess2"])/x["bath"],float(row["excess_gap"]))
                self.assertGreater(x["min_ratio"],0)
                self.assertLess(x["scatter_depth"],1)
                # Rounded up to the next decade above the observed maxima.
                self.assertLess(x["gap"]/x["scale"],1e-13)
                self.assertLess(abs(float(row["both_delta"])),1e-9 if i<=255 else 1e-6)

    def test_coupled_clocks_and_flux(self):
        initial = read(CONTROL/"initial.csv")
        self.assertEqual(len(initial),48)
        self.assertTrue(all(int(row["changed"])==0 for row in initial))
        histories = (read(CONTROL/"balance.csv"),read(CONTROL/"baseline-balance.csv"),
                     read(CONTROL/"settling.csv")[1:],read(CONTROL/"ir-audit.csv"))
        for new,old,shell,audit in zip(*histories,strict=True):
            for key in ("step","time_s","time_lo_s"):
                self.assertEqual(len({float(x[key]) for x in (new,old,shell,audit)}),1)
            self.assertEqual(float(new["excess2"]),float(audit["solver_excess"]))
            self.assertEqual(float(new["temp_jump_K"]),float(shell["centre_minus_next_K"]))
            for row in (new,old):
                divergence = 3*float(row["corrected_flux"])/float(row["r_cm"])
                self.assertEqual(divergence,float(row["divergence"]))
                self.assertEqual(divergence/float(row["source"]),float(row["div_over_source"]))

    def test_paired_power(self):
        for name in ("red","z19"):
            powers = read(RAYS/(name+"-power.csv"))
            history = read(RAYS/(name+".csv"))
            errors = {"direct":[],"paired":[]}
            for row,base in zip(powers,history,strict=True):
                self.assertEqual(row["step"],base["step"])
                self.assertEqual(row["time_s"],base["time"])
                self.assertEqual(row["time_lo_s"],base["time_lo_s"])
                self.assertEqual(row["dt_s"],base["dt"])
                for key in errors:
                    errors[key].append(abs(float(row[key])/float(row["reference"])-1))
            self.assertLess(max(errors["paired"]),max(errors["direct"]))
            self.assertLess(max(errors["paired"]),1e-10)
            if name=="z19":
                self.assertEqual(len({x["time_s"] for x in powers[351:354]}),1)
                self.assertEqual(len({x["time_lo_s"] for x in powers[351:354]}),3)
                self.assertGreater(float(powers[-1]["rounded_gap"]),float(history[-1]["gap"]))

    def test_numerical_endpoint(self):
        root = RAYS/"cloud"
        status = tomllib.loads((root/"status.toml").read_text())
        end = tomllib.loads((root/"latest.toml").read_text())
        self.assertEqual(status["state"],"failed")
        self.assertEqual(status["step"],end["step"])
        self.assertEqual(status["checkpoint"],end["file"])
        pins = (root/"prefix.sha256").read_text().splitlines()
        self.assertEqual(pins[-1],end["sha256"]+"  ck/"+end["file"])
        last = read(root/"solver.csv")[-1]
        for key in ("step","dt_s","time_s","time_lo_s"):
            self.assertEqual(float(last[key]),status[key])
        gain = read(root/"gain.csv")
        self.assertEqual([int(x["step"]) for x in gain],list(range(358,366)))
        for row in gain:
            self.assertEqual(int(row["shell"]),2)
            self.assertLess(float(row["absorb"]),0)
            self.assertGreater(float(row["absorb"])+float(row["scatter"]),0)

    def test_failed_retry_trace(self):
        root = RAYS/"cloud"
        stages = read(root/"retry.csv")
        status = tomllib.loads((root/"status.toml").read_text())
        end = status["step"]
        dt = status["dt_s"]
        # Only returned stages are in the CSV. The final endpoint threw.
        self.assertEqual([(int(r["step"]),float(r["proposal"]),float(r["theta"]),
                           int(r["converged"])) for r in stages],
                         [(end,2*dt,0.5,1),(end,2*dt,1,0),(end,2*dt,1,0),
                          (end,dt,0.5,1),(end,dt,1,1),(end+1,dt,0.5,0),
                          (end+1,dt/2,0.5,1)])
        self.assertEqual([float(stages[4][f"T{i}_K"]) for i in range(1,4)],
                         [float(r["T_K"]) for r in read(root/"centre.csv")[-3:]])
        text = (root/"retry.txt").read_text()
        self.assertIn("vef_source: kappa_P + sigma_S <= 0",text)
        self.assertIn("T="+stages[-1]["T2_K"],text)
        self.assertEqual(float(text.split()[-1]),status["attempt_dt_s"])
        self.assertEqual(dt/4,status["attempt_dt_s"])

    def test_pressure_sensitivity_coverage(self):
        rows = read(RAYS/"red-audit.csv")
        available = [r for r in rows if r["trial_drive"]]
        self.assertEqual(available,rows[:76])
        flips = [int(r["step"]) for r in available if float(r["original_drive"])>0>float(r["trial_drive"])]
        self.assertEqual(flips,list(range(33,77)))

    def test_pulse_convergence(self):
        rows = read(RAYS/"pulse.csv")
        for t in (0.25,0.5,0.75,1.0):
            subset = [r for r in rows if float(r["t"])==t and int(r["steps"])==4*int(r["n"])]
            self.assertEqual([int(r["n"]) for r in subset],[16,32,64,128,256])
            errors = [float(r["volume_l1"]) for r in subset]
            self.assertTrue(all(a>b for a,b in zip(errors,errors[1:])))
