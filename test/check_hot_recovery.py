"""Audit the Run 98 stage at which both thermal proposals were rejected."""
from collections import Counter
from itertools import groupby
import json
from pathlib import Path
import sys
import tomllib

from check_growth_window import trajectory
from check_hot_proposal import SOURCES
from check_lw_cycle import estimates
from check_lw_retry_terms import omit_group
from check_native_cloud_lw import stopping_counts
from check_thermal_retry import measure
from cloud_prefix import file_digest, pinned_provenance
from cloud_retry_cost import C2, GAMMA
from cloud_spectrum import check, checkpoint
from compare_cloud_states import compare
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def reference(root,*,window=(660,668,665)):
    first_step,last_step,start=window
    pin=root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(first_step,last_step+1))
    meta=json.loads((root/"provenance.json").read_text())
    check(meta["git"]=="c65077b53d199de2a43b4af495bbd7a31755e6ea","Unexpected reference")
    for name in SOURCES:
        path="src/solver/"+name
        check(file_digest(root/"source"/path)==meta["files"][path],"Different observer source")
    first=next(iter(records(pin/"diagnostics.csv")))
    steps=reference_window(pin,first_step,last_step,slice_clock=stamp(first,"time"))
    i=start-first_step
    check(0<i<len(steps),"Start must be inside the captured interval")
    return steps[i-1],steps[i],int(float(first["nz"]))


def verify_stage(data,*,source="retry",window=(660,668,665),retry=True):
    root=data/source
    prev,step,nz=reference(root,window=window)
    control=data/"control"
    seq,_=trajectory(root,control,window[2],prev,[step])
    row,=seq
    check(all(row[k]==step[k] for k in ("dt_s","rejected_newton","rejected_error","gmres")) and
          row["err_est"]==step["error_estimate"] and row["accepted_newton"]==step["newton"],
          "Changed step decisions")
    cfg=tomllib.loads((root/"config.toml").read_text())["solver"]
    dt=float(step["dt_s"])
    check(int(step["rejected_newton"])==int(retry) and int(step["rejected_error"])==0 and
          float(row["proposal_s"])==dt*(2 if retry else 1),"Unexpected retry schedule")
    stages=[r for r in records(root/"pin/h2_stages.csv") if r["step"]==step["step"]]
    mid,end=stages
    n=cfg["newton_max_iter"] if retry else 0
    m=int(mid["solves"])
    durations=[(2*dt*GAMMA,.5)]*n+[(dt*GAMMA,.5)]*m+[(dt*C2,1.)]*int(end["solves"])
    calls=list(records(control/"returns.csv"))
    check([(float(r["dt"]),float(r["theta"])) for r in calls]==durations,"Missing stage calls")
    updates=list(records(control/"updates.csv"))
    check(all(r["step"]==step["step"] for r in updates),"Mixed steps")
    for stage,start,stop in ((mid,n,n+m),(end,n+m,len(calls))):
        previous=int(calls[start-1]["gmres"]) if start else 0
        check(sum(int(r["niters"]) for r in calls[start:stop])==int(stage["newton"]) and
              int(calls[stop-1]["gmres"])-previous==int(stage["gmres"]),
              "Stage cost mismatch")
    check(int(calls[-1]["gmres"])==int(step["gmres"]),"Missing linear work")
    decisions=list(records(control/"decisions.csv"))
    attempted={int(r["call"]) for r in decisions}
    check(len(calls)==int(row["thermal_trials"]) and
          set(range(1,n+1))<=attempted<=set(range(1,len(calls)+1)),
          "Missing thermal trial on rejected stage")
    check(sum(r["reason"]=="accepted" for r in decisions)==int(row["thermal_accepted"]),
          "Missing accepted correction")
    gates=list(records(control/"gates.csv"))
    return cfg["newton_tol"],nz,calls,updates,decisions,gates,n,n+m


def audit(data,**kwargs):
    tol,nz,calls,updates,decisions,gates,n,split=verify_stage(data,**kwargs)
    start=0
    def by_call(data):
        ids=[int(r["call"]) for r in data]
        check(ids==sorted(ids),"Out of order solver trace")
        return {k:list(v) for k,v in groupby(data,lambda r:int(r["call"]))}
    groups,shells=by_call(decisions),by_call(gates)
    check(set(shells)==set(range(1,len(calls)+1)),"Incomplete solver trace")
    for i,call in enumerate(calls,1):
        check(i==int(call["call"]) and call["converged"]=="true","Unexpected Newton exit")
        stop=start+int(call["niters"])
        current=updates[start:stop]
        check(current[-1]["gmres_total"]==call["gmres"] and
              all(u["dt"]==call["dt"] and u["theta"]==call["theta"] for u in current),
              "Changed correction sequence")
        start=stop
        rows,pair=shells[i],groups.get(i,[])
        raw=measure(rows[:nz],call,nz,tol,"before")
        if not pair:
            # The pinned solver returns before the first proposal only
            # if the frozen combined-row mask has changed after Newton.
            check(i>n and len(rows)==nz and raw["failures"],"Unexpected missing proposal")
            continue
        check(raw["failures"] and len(rows)==(1+len(pair))*nz and
              [r["with_ir"] for r in pair] in (["true"],["true","false"]),"Incomplete thermal test")
        stage="failed_TR" if i<=n else "TR" if i<=split else "BDF"
        for j,r in enumerate(pair,1):
            after=rows[j*nz:(j+1)*nz]
            fixed=measure(after,call,nz,tol,"after")
            check(all(a["change"]==r["change"] and a["combined"]==b["combined"]
                      and (j==1 or a["E1"]==b["E1"]) for a,b in zip(after,rows[:nz])) and
                  r["reason"]==("gas" if fixed["failures"] else "accepted") and
                  (r["reason"]!="accepted" or j==len(pair)), "Wrong thermal outcome")
            yield dict(call=i,stage=stage,with_ir=r["with_ir"],reason=r["reason"],
                       gmres_total=call["gmres"],newton=len(current),
                       **stopping_counts(current,tol),before=raw["ratio"],**fixed,**omit_group(after))
    check(start==len(updates),"Extra Newton updates")


def rounding(data,out):
    root=data/"retry"
    folder=data/"rounded"
    pin=root/"pin"
    first=next(iter(records(pin/"diagnostics.csv")))
    ref=reference_window(pin,660,668,slice_clock=stamp(first,"time"))
    original=ref[5:7]
    steps,end=trajectory(root,folder,665,ref[4],original)
    trial,=steps
    dt=float(trial["dt_s"])
    check(dt==float(trial["proposal_s"]) and trial["rejected_newton"]==trial["rejected_error"]=="0",
          "Expected the entire proposal")
    calls=list(records(folder/"returns.csv"))
    check(len(calls)==int(trial["thermal_trials"]) and
          int(calls[-1]["gmres"])==int(trial["gmres"]) and
          sum(int(r["niters"]) for r in calls)==int(trial["accepted_newton"]),
          "Inconsistent thermal work")
    check(all(r["converged"]=="true" and int(r["call"])==i and
              float(r["dt"])==dt*{.5:GAMMA,1.:C2}[float(r["theta"])]
              for i,r in enumerate(calls,1)),"Wrong stage duration")
    changes=list(records(folder/"changes.csv"))
    for i,shells in groupby(changes,lambda r:int(r["call"])):
        rows=list(shells)
        check(1<=i<=len(calls) and all(all(r[key]==calls[i-1][key] for key in ("dt","theta"))
              for r in rows),"Wrong stage for correction")
        possible=all(int(r["groups"]) for r in rows)
        check(all(r["possible"]==str(possible).lower() and
                  r["closed"]==str(possible).lower() for r in rows),"Incorrect joint outcome")
        for r in rows:
            mask=int(r["groups"])
            check(0<=mask<64 and mask%2==0 and mask.bit_count()<=int(r["available"])<=5 and
                  abs(float(r["gas"]))>1 and (abs(float(r["predicted"]))<=1)==bool(mask)
                  and (abs(float(r["ratio"]))<=1)==possible,"Invalid rounding record")
    results=[]
    for name,seq in (("original",original),("joint",steps)):
        row=summary(name,seq)
        del row["wall_s"]
        check(row["duration_s"]==dt,"Different elapsed time")
        results.append(row)
    save(out/"work.csv",results)
    save(out/"errors.csv",estimates(folder))
    save(out/"profiles.csv",compare(checkpoint(root,667),end))
    save(out/"applied.csv",(r for r in changes if r["possible"]=="true"))


if __name__=="__main__":
    data,out=map(Path,sys.argv[1:])
    report=list(audit(data))
    out.mkdir()
    save(out/"recovery.csv",report)
    rounding(data,out)
    for ir in ("true","false"):
        failures=[r for r in report if r["with_ir"]==ir and r["reason"]=="gas"]
        print(ir,len(failures),Counter(r["largest_group"] for r in failures),
              Counter(r["shell"] for r in failures),
              [sum(r[f"without_{g}"]>1 for r in failures) for g in range(1,7)])
