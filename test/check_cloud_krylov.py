"""Audit the weighted Arnoldi residual trace against managed cloud checkpoints."""
from collections import Counter
from itertools import groupby
import json
import math
from pathlib import Path
import subprocess
import sys

from check_ir_infall import HELD, PROBES
from cloud_prefix import file_digest
from cloud_spectrum import check, checkpoint
from compare_cloud_states import compare
from compare_projection_window import records, save
from refinement_cost import stamp


def inspect(call,rows):
    step,index,k=(int(call[s]) for s in ("step","id","k"))
    check([int(r["k"]) for r in rows]==list(range(k+1)) and k>0,"Missing Arnoldi vector")
    fields=list(rows[0])[list(rows[0]).index("share")+1:]
    check(float(rows[0]["relative"])==1. and float(rows[-1]["relative"])==float(call["estimate"]),
          "Wrong endpoints")
    for row in rows:
        check(int(row["step"])==step and int(row["id"])==index,"Mismatched solve")
        values=[float(row[f]) for f in fields]
        check(math.isfinite(float(row["norm2"])) and float(row["norm2"])>0,"Degenerate residual")
        check(all(x>=0 for x in values) and math.isclose(math.fsum(values),1.,rel_tol=len(fields)*sys.float_info.epsilon),
              "Invalid squared shares")
        check(max(values)==float(row["share"])==float(row[row["family"]]) and
              0<=float(row["fraction"])<=float(row[row["peak"]]),"Wrong leading residual")
    check(all(0<=float(b["relative"])<=float(a["relative"]) for a,b in zip(rows,rows[1:])),
          "Residual increased")
    return fields


def audit(root,trace):
    calls=list(records(trace/"calls.csv"))
    groups=groupby(records(trace/"residuals.csv"),lambda r:int(r["id"]))
    steps={int(r["step"]):r for r in records(root/"solver.csv")}
    vectors={}
    choices={}
    trials=list(PROBES)
    if trace.name=="choose":
        choices={int(r["step"]):r for r in records(trace/"choices.csv")}
        trials.extend(HELD)
        check(set(choices)==set(trials),"Wrong choices")
    summaries=[]
    for i,(call,(index,stream)) in enumerate(zip(calls,groups,strict=True),1):
        check(i==index==int(call["id"]),"Nonsequential solves")
        rows=list(stream)
        fields=inspect(call,rows)
        vectors[i]=rows
        check(call["corrected"] in ("true","false") and 0<float(call["rtol"])<=1,"Bad tolerance")
        if call["corrected"]=="true":
            check(math.isfinite(float(call["direct"])) and float(call["direct"])>=0,"Bad direct check")
    work=[]
    used=[]
    cases=[(trace.name,i) for i in trials]
    if choices:
        cases.extend(("reference",i) for i in HELD)
    for label,step in cases:
        live=steps[step]
        control=label in ("trace","reference")
        case=trace/(f"control-{step}" if label=="reference" else str(step))
        trial,=records(case/"sequence.csv")
        check(stamp(live,"time")==stamp(trial,"time") and float(live["dt_s"])==float(trial["dt_s"])
              and int(trial["step"])==step,"Replay changed timestep")
        selected=[r for r in calls if int(r["step"])==step]
        unchanged=control
        if choices:
            choice=choices[step]
            first=int(choice["id"])
            selected=[r for r in selected if (int(r["id"])<first)==control]
            measured=vectors[first][-1]
            check(float(calls[first-1]["direct"])<=float(calls[first-1]["rtol"])
                  and measured["family"]==choice["family"] and
                  int(choice["group"])==(2 if measured["family"]=="F2" else 3),
                  "First checked direction disagrees with assigned group")
            if not control:
                check(int(selected[0]["id"])==first,"Missing initial corrected solve")
                unchanged=int(choice["group"])==3
        if unchanged:
            check(int(live["newton"])==int(trial["accepted_newton"]) and live["gmres"]==trial["gmres"],
                  "Control changed iteration count")
            for block in ("/state","/controller","/meta"):
                subprocess.run(["h5diff","-q",checkpoint(root,step),case/f"trial-{step}.h5",block,block],check=True)
        used.extend(int(r["id"]) for r in selected)
        # Classify the residual *entering* each Krylov iteration.
        pending=[row for c in selected for row in vectors[int(c["id"])][:-1]]
        check(len(pending)==sum(int(c["k"]) for c in selected)==int(trial["gmres"]),"Incorrect trace cost")
        corrected=[c for c in selected if c["corrected"]=="true"]
        failures=[c for c in corrected if float(c["direct"])>float(c["rtol"])]
        check(all(int(c["id"])<len(calls) and calls[int(c["id"])]["corrected"]=="false"
                  and int(calls[int(c["id"])]["step"])==step for c in failures),"Missing band fallback")
        cost,=records(case/"cost.csv")
        rad,=records(case/"radiation.csv")
        check(int(cost["step"])==int(rad["step"])==step,"Misplaced ledger")
        check(float(trial["dE_tot"])+float(trial["flux_work"])-float(trial["src_net"])
              ==float(trial["imbalance"]),"Wrong energy ledger")
        work.append(dict(case=label,step=step,solves=len(selected),fresh=sum(
            c["column_reuse"]==c["row_reuse"]=="false" for c in selected),
            corrected=len(corrected),fallbacks=len(failures),
            max_direct_gap=max((abs(float(c["direct"])-float(c["estimate"])) for c in corrected),default=None),
            norm2_gap=max(abs(1-float(r["norm2"])) for r in pending),
            **{k:trial[k] for k in ("dt_s","next_s","accepted_newton","gmres","transfers","reuses",
                "rejected_newton","rejected_error","err_est","imbalance","escaped_erg","held_erg")},
            continuum_abs_erg=rad["absolute_erg"],wall_s=cost["wall_s"],compile_s=cost["compile_s"],
            allocated=cost["bytes"],peak_rss=cost["peak_rss_bytes"]))
        counts=Counter(r["family"] for r in pending)
        for name in fields:
            lead=[r for r in pending if r["family"]==name]
            if not lead:
                continue
            peak=[int(r["location"]) for r in lead if r["peak"]==name]
            summaries.append(dict(case=label,step=step,field=name,leads=counts[name],
                           largest_row=len(peak),min_location=min(peak,default=None),max_location=max(peak,default=None),
                           sum_squared_shares=math.fsum(float(r[name]) for r in pending)))
    check(sorted(used)==list(range(1,len(calls)+1)),"Unaccounted linear solves")
    return summaries,work


def analyze(folder,out):
    root=folder/"reconstructed"
    meta=json.loads((root/"provenance.json").read_text())
    for source in ("src/solver/GMRES.jl","src/solver/LWResponse.jl"):
        check(file_digest(root/"source"/source)==meta["files"][source],"Unpinned solver source")
    leads,work,profiles=[],[],[]
    for name in ("trace","second","choose"):
        rows,costs=audit(root,folder/name)
        leads.extend(rows)
        work.extend(costs)
        if name!="trace":
            for step in ((*PROBES,*HELD) if name=="choose" else PROBES):
                path=folder/name/str(step)/f"trial-{step}.h5"
                profiles.extend(dict(case=name,step=step,**row) for row in compare(checkpoint(root,step),path))
    save(out/"leads.csv",leads)
    save(out/"linear.csv",work)
    save(out/"states.csv",profiles)
    save(out/"choices.csv",records(folder/"choose/choices.csv"))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    analyze(*map(Path,sys.argv[1:]))
