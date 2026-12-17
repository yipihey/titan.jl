"""Reconstruct the separate gas energy test at each Newton return of one retry."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_native_retry_work import read, require, work
from cloud_prefix import pinned_provenance
from cloud_retry_cost import GAMMA, C2


def measure(rows,call,nz,tol,phase):
    require([int(r["k"]) for r in rows]==list(range(1,nz+1)),"Partial radial profile")
    defect=[]
    for r in rows:
        require(r["phase"]==phase and float(r["tol"])==tol and
                all(r[k]==call[k] for k in ("call","dt","theta")),"Mixed gas checks")
        energy=float(r["acoustic"])
        require(energy>0 and math.isfinite(energy) and r["combined"] in ("true","false"),
                "Bad energy scale or flag")
        gas=float(r["temperature"])
        if r["combined"]=="true":
            # Reconstruct in group order as in the native held-field test.
            total=0.
            for g in range(1,7):
                total+=float(r[f"row{g}"])
            gas-=total
        value=abs(gas)*float(call["dt"])
        require(math.isfinite(value) and gas==float(r["gas"]) and
                r["closed"]==str(value<=tol*energy).lower(),"Inconsistent gas check")
        defect.append(value/energy/tol)
    index=max(range(nz),key=defect.__getitem__)
    r=rows[index]
    scale=float(call["dt"])/float(r["acoustic"])/tol
    terms=[float(r[f"row{g}"])*scale for g in range(1,7)]
    return dict(shell=index+1,failures=sum(r["closed"]=="false" for r in rows),
                ratio=defect[index],combined=r["combined"],temperature=float(r["temperature"])*scale,
                largest_group=1+max(range(6),key=lambda j:abs(terms[j])),
                **{f"group{g}":x for g,x in enumerate(terms,1)})


def single_retry(original,trial):
    """Check one rejected trapezoid followed by two accepted stages."""
    event,=read(trial/"solver.csv")
    n=int(event["step"])
    pinned_provenance(original,original/"pin/prefix.sha256",[n-1,n])
    for name in ("solver.csv","conservation.csv","h2_stages.csv","radiation_budget.csv",
                 "radiation_midpoints.csv"):
        expected=[row for row in read(original/"pin"/name) if row["step"]==event["step"]]
        if name=="solver.csv":
            # Only the wall time can differ. work() checks the replay.
            actual=[row for row in read(original/name) if row["step"]==event["step"]]
        else:
            actual=read(trial/name)
        require(expected and expected==actual,"Original ledger mismatch "+name)
    cfg=tomllib.loads((original/"config.toml").read_text())["solver"]
    status=tomllib.loads((trial/"status.toml").read_text())
    calls=list(work(original,trial,newton_only=True))
    require(event["rejected_newton"]=="1" and event["rejected_error"]=="0" and
            all(c["converged"]=="true" for c in calls),"Unexpected retry history")
    limit=cfg["newton_max_iter"]
    mid,end=read(trial/"h2_stages.csv")
    dt=float(event["dt_s"])
    split=limit+int(mid["solves"])
    require(len(calls)==split+int(end["solves"]),"Unaccounted calls")
    for segment,theta,duration in ((calls[:limit],.5,2*GAMMA*dt),
                                   (calls[limit:split],.5,GAMMA*dt),(calls[split:],1.,C2*dt)):
        require(all(float(c["dt"])==duration and float(c["theta"])==theta for c in segment),
                "Unexpected stage or duration")
    for stage,segment in ((mid,calls[limit:split]),(end,calls[split:])):
        require(sum(c["linear_work"] for c in segment)==int(stage["gmres"]) and
                sum(int(c["niters"]) for c in segment)==int(stage["newton"]),"Stage mismatch")
    return event,cfg,status,calls,limit,split


def audit(original,trial):
    event,cfg,status,calls,limit,_=single_retry(original,trial)
    require(len(calls)==status["thermal_trials_this_process"],"Missing thermal trials")
    tol=cfg["newton_tol"]
    nz=status["nz"]
    rows=read(trial/"gates.csv")
    remaining=0
    passed=0
    for i,c in enumerate(calls):
        before,after=rows[remaining:remaining+nz],rows[remaining+nz:remaining+2*nz]
        remaining+=2*nz
        raw=measure(before,c,nz,tol,"before")
        fixed=measure(after,c,nz,tol,"after")
        require(raw["failures"]>0,"Unexpected initial gas closure")
        delta=max(abs(float(a[k])-float(b[k]))/float(b[k])
                  for a,b in zip(after,before) for k in ("E2","E3","E4","E5","E6")
                  if float(b[k])>0)
        require(all(a["E1"]==b["E1"] and a["combined"]==b["combined"] and
                    float(a["change"])==delta for a,b in zip(after,before)),"Wrong correction")
        passed+=fixed["failures"]==0
        yield dict(call=c["call"],discarded=i<limit,linear=c["linear_work"],lw_peak_work=c["lw_work"],
                   lw_update_only=c["lw_only"],lw_residual_only=c["lw_residual_only"],
                   before_shell=raw["shell"],before_ratio=raw["ratio"],change=delta,**fixed)
    require(remaining==len(rows) and passed==status["thermal_accepted_this_process"],
            "Additional trials or rejection after gas check")
    require(int(event["h2_transfers"])+int(event["h2_reuses"])==3+passed,
            "Expected one initial field per stage plus one per successful correction")


if __name__=="__main__":
    records=list(audit(*map(Path,sys.argv[1:])))
    writer=csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
