"""Reconstruct the Run 93 step-245 stage sequence and gas rejections."""
import csv
from itertools import groupby
from pathlib import Path
import sys
import tomllib

from check_thermal_retry import GAMMA, C2, read, require, pinned_provenance, work, measure


def corrections(trial,calls,cfg):
    status = tomllib.loads((trial/"status.toml").read_text())
    nz,tol = status["nz"],cfg["solver"]["newton_tol"]
    profiles = groupby(read(trial/"gates.csv"),lambda r:int(r["call"]))
    gates = []
    for c,(i,group) in zip(calls,profiles,strict=True):
        rows = list(group)
        require(c["converged"]=="true" and int(c["call"])==i and len(rows) in (nz,2*nz),
                "Invalid gas trial")
        raw = measure(rows[:nz],c,nz,tol,"before")
        require(raw["failures"]>0,"Corrected a closed gas field")
        # The correction can return before any new field is evaluated.
        tested = len(rows)>nz
        result = measure(rows[nz:],c,nz,tol,"after") if tested else raw
        gates.append(dict(call=i,dt=c["dt"],theta=c["theta"],tested=tested,
                          before=raw["ratio"],**result))
    require(len(gates)==status["thermal_trials_this_process"] and
            sum(not r["failures"] for r in gates)==status["thermal_accepted_this_process"],
            "Gas checks do not account for decisions")
    return gates


def audit(source,trial):
    pinned_provenance(source,source/"pin/prefix.sha256",[244,245])
    event, = read(trial/"solver.csv")
    require(event["step"]=="245" and event["mode"]=="be_fallback" and
            event["rejected_newton"]=="2" and event["rejected_error"]=="0",
            "Unexpected fallback")
    for name in ("conservation.csv","h2_stages.csv","radiation_budget.csv","radiation_midpoints.csv"):
        expected = [s for s in read(source/"pin"/name) if s["step"]==event["step"]]
        require(expected==read(trial/name),"Changed ledger "+name)
    calls = list(work(source,trial,newton_only=True))
    cfg = tomllib.loads((source/"config.toml").read_text())
    gates = corrections(trial,calls,cfg)
    limit = cfg["solver"]["newton_max_iter"]
    dt = float(event["dt_s"])
    # A BDF failure with cross-stage reuse permitted restarts that
    # solve once at the same duration with a fresh preconditioner.
    stages = [list(group) for _,group in groupby(calls,lambda c:(c["dt"],c["theta"]))]
    require(len(stages)==5 and len(stages[2])==2*limit,"Expected two BDF solves")
    stages[2:3] = [stages[2][:limit],stages[2][limit:]]
    names = ("TR1","TR2","BDF_reuse","BDF_fresh","TR3","BE")
    lengths = (GAMMA*4*dt,GAMMA*2*dt,C2*2*dt,C2*2*dt,GAMMA*dt,dt)
    endpoint, = read(trial/"h2_stages.csv")
    require(endpoint["stage"]=="endpoint" and len(stages[-1])==int(endpoint["solves"]) and
            sum(c["linear_work"] for c in stages[-1])==int(endpoint["gmres"]) and
            sum(int(c["niters"]) for c in stages[-1])==int(event["newton"]),
            "BE stage mismatch")
    require(len(stages)+sum(not g["failures"] for g in gates)==
            int(event["h2_transfers"])+int(event["h2_reuses"]),"Line request mismatch")
    for name,group,h in zip(names,stages,lengths,strict=True):
        theta = 0.5 if name.startswith("TR") else 1.
        require(all(float(c["theta"])==theta and float(c["dt"])==h for c in group),
                "Stage clock mismatch")
        for c in group:
            g = gates[int(c["call"])-1]
            yield dict(stage=name,work=c["linear_work"],lw_peak=c["lw_work"],
                       lw_only=c["lw_only"],lw_residual_only=c["lw_residual_only"],
                       **g)


if __name__=="__main__":
    rows = list(audit(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
