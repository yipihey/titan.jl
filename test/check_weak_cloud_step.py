"""Compare isolated step 83 and 97 replays with committed native checkpoints.

PYTHONPATH=scripts python3 -B test/check_weak_cloud_step.py EXTRACTED_ROOT
"""
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_native_cloud_lw import attempts, read, require
from compare_cloud_states import read as state, checkpoint_config
from lw_budget import band
from native_collapse import verify_lines


def same_state(control, trial, step):
    name = f"ck/ck_{step:09d}.h5"
    subprocess.run(["h5diff","-q",control/name,trial/name],check=True)


def compare(root, name, step, *, provisional=False, control_replay=False, report_estimator=False):
    control = root/"z71-collapse"
    replay = root/name
    same_state(control,replay,step-1)
    key = f"ck/ck_{step:09d}.h5"
    cfg,clock,reference = state(control/key,precise=True)
    config,trial_clock,trial = state(replay/key,precise=True)
    require(cfg==config and reference["r"]==trial["r"],"Different configuration or mesh")
    cfg = checkpoint_config(config)
    group,factor = band(cfg["radiation"]["edges_ev"])
    original, = [r for r in read(control/"solver.csv") if int(r["step"])==step]
    cost, = read(replay/"solver.csv")
    require(int(cost["step"])==step and trial_clock==(float(cost["time_s"]),float(cost["time_lo_s"])),
            "Different replay clock")
    if name=="replay83" or (control_replay and original["rejected_error"]=="0"):
        same_state(control,replay,step)
        require(all(v==original[k] for k,v in cost.items() if k!="wall_s"),"Changed decisions")
    if name!="weak83":
        require(clock==trial_clock and cost["dt_s"]==original["dt_s"],"Expected exact equal time")
    corrections = read(replay/"corrections.csv")
    tol = cfg["solver"]["newton_tol"]
    checks = list(attempts(cost,read(replay/"errors.csv"),corrections,tol))
    require(int(corrections[-1]["gmres_total"])==int(cost["gmres"]), "GMRES mismatch")
    ledger, = read(replay/"conservation.csv")
    verify_lines(read(replay/"h2_stages.csv"),ledger,float(cost["dt_s"]),cfg["solver"]["h2_coupling_tol"])
    original_energy, = [r for r in read(control/"conservation.csv") if int(r["step"])==step]
    decisions = replay/"decisions.csv"
    gates = read(decisions) if decisions.exists() else []
    require(provisional or bool(gates)==name.startswith(("weak","fixed")), "Unexpected guard decisions")
    kept = 0
    for gate in gates:
        c = corrections[int(gate["correction"])-1]
        require(float(c["nonlw"])<=tol<float(c["lw"])<=math.sqrt(tol),"Invalid update candidate")
        limits = [float(gate[k]) for k in ("exposure","heat","impulse","defect")]
        require(all(0<=v<math.inf for v in limits) and
                float(gate["limit"])==min(tol,cfg["solver"]["h2_coupling_tol"]) and
                gate["ok"]==str(max(limits)<=float(gate["limit"])).lower(),"Wrong physical decision")
        kept += gate["ok"]=="true"
    record = dict(name=name,step=step,dt_s=cost["dt_s"],
                  clock_delta_s=math.fsum((*trial_clock,-clock[0],-clock[1])),
                  newton=len(corrections),accepted_newton=cost["newton"],gmres=cost["gmres"],
                  transfers=cost["h2_transfers"],retries=len(checks)-1,wall_s=cost["wall_s"],
                  lw_only=sum(r["lw_only_update"] for r in checks),passed=kept,vetoes=len(gates)-kept)
    # Compare spatial differences only for equal clocks.
    if control_replay:
        require(reference==trial,"Different physical state after capping the retry")
    for k in ("rho","T","u","x_chem_2","x_chem_6","E_1",f"E_{group}",f"F_{group}"):
        delta = max(abs(x-y) for x,y in zip(reference[k],trial[k],strict=True))
        record[k+"_max_abs"] = delta if clock==trial_clock else None
        record[k+"_over_peak"] = delta/max(map(abs,reference[k])) if clock==trial_clock else None
    record["unshielded_delta"] = (factor*float(cost["dt_s"])*record[f"E_{group}_max_abs"]
                                  if clock==trial_clock else None)
    record["escaped_relative"] = (float(ledger["h2_escaped_erg"])/float(original_energy["h2_escaped_erg"])-1
                                   if clock==trial_clock else None)
    if report_estimator:
        record.update({k:checks[-1][k] for k in ("winner","component","error","lw_error")})
    return record


if __name__=="__main__":
    rows = [compare(Path(sys.argv[1]),name,step) for name,step in
            (("replay83",83),("weak83",83),("strict83",83),("fixed83",83),("fixed97",97))]
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
