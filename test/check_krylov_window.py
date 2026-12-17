"""Verify a contiguous group-selection trial against the archived managed run."""
import argparse
from decimal import localcontext
from itertools import groupby
import json
import math
from pathlib import Path
import shutil
import subprocess

from check_growth_window import trajectory
from cloud_prefix import pinned_provenance, file_digest
from cloud_ray_balance import ray_grid, history, balance
from cloud_slice import archive
from cloud_spectrum import checkpoint, check, difference
from compare_cloud_states import compare, differences, read
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp

SOURCES = ("src/solver/GMRES.jl","src/solver/LWResponse.jl")


def interval(warm,stop,repeat):
    # Same arguments as cloud_krylov_window.jl. The cold restart
    # must be in the trial interior, after a freely advanced step.
    check(1<=warm and warm+1<repeat<stop,"Expected WARM+1 < RESTART < STOP")
    return warm-1,stop,repeat


def capture(run,out,start,stop):
    archive(run,start,stop,out)
    shutil.copyfile(checkpoint(run,0),checkpoint(out,0))
    for name in SOURCES:
        path=Path("source")/name
        (out/path).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(run/path,out/path)


def same_state(a,b):
    check(read(a)[0]==read(b)[0],"Configuration changed")
    for key in ("/state","/controller","/meta"):
        subprocess.run(["h5diff","-q",a,b,key,key],check=True)


def cold_start(row,original,newton_key):
    # A fresh workspace recomputes the H2 field at the left endpoint.
    check(all(row[k]==original[k] for k in ("gmres","dt_s","rejected_newton","rejected_error"))
          and row["accepted_newton"]==original[newton_key],"Changed solve on restart")
    check(int(row["transfers"])==int(original["transfers"])+1 and
          int(row["reuses"])==int(original["reuses"])-1,"Unexpected cache work")


def selection(row,choice,solves):
    step=int(row["step"])
    check(solves and step==int(choice["step"]) and all(int(s["step"])==step for s in solves),
          "Wrong choice or solve step")
    check(int(solves[0]["id"])==int(choice["id"]) and 0<float(choice["fraction"])<=1,
          "Wrong first solve")
    group=int(choice["group"])
    # This audit requires every direction to pass its direct residual
    # check. A fallback would require tracing the second solve too.
    check(group==(2 if choice["family"]=="F2" else 3),
          "Changed selection rule")
    # A reused band must keep its own angular factor. The first
    # factor on this step must be fresh for these probes.
    builds={2:0,3:0}
    work={2:0,3:0}
    applied=None
    for i,s in enumerate(solves):
        check(all(s[f] in ("true","false") for f in ("column_reuse","row_reuse")),"Unknown reuse")
        fresh=s["column_reuse"]==s["row_reuse"]=="false"
        if fresh:
            applied=group if i else 3
            builds[applied]+=1
        check(applied is not None and s["corrected"]=="true" and int(s["k"])>0 and
              0<float(s["rtol"])<=1 and 0<=float(s["direct"])<=float(s["rtol"]),
              "Invalid angular factor or rejected direction")
        work[applied]+=int(s["k"])
    check(sum(work.values())==int(row["gmres"]),"Untraced Krylov iterations")
    return dict(step=step,first=choice["family"],fraction=choice["fraction"],requested=group,
                builds2=builds[2],builds3=builds[3],gmres2=work[2],gmres3=work[3],solves=len(solves),
                dt_s=row["dt_s"],proposal_s=row["proposal_s"],cap_s=row["cap_s"],
                capped=float(row["cap_s"])<float(row["proposal_s"]),
                max_direct_ratio=max(float(c["direct"])/float(c["rtol"]) for c in solves))


def audit_choices(folder,trial):
    calls=list(records(folder/"direct.csv"))
    check(all(int(b["id"])==int(a["id"])+1 for a,b in zip(calls,calls[1:])),"Missing linear solve")
    grouped=groupby(calls,lambda x:int(x["step"]))
    warm,solves=next(grouped)
    check(warm==int(trial[0]["step"]) and sum(int(c["k"]) for c in solves)==int(trial[0]["gmres"]),
          "Warm control work changed")
    for row,choice,(_,part) in zip(trial[1:],records(folder/"choices.csv"),grouped,strict=True):
        yield selection(row,choice,list(part))


def costs(managed,trial):
    for case,steps in (("managed",managed),("adaptive",trial)):
        totals=summary(case,steps)
        key="newton" if case=="managed" else "accepted_newton"
        yield dict(**totals,newton=sum(int(row[key]) for row in steps))


def free_profile(reference,trial):
    """Compare equal step counts, exposing the time offset for every field."""
    a,t,x=read(reference,precise=True)
    b,u,y=read(trial,precise=True)
    check(a==b and x.keys()==y.keys() and x["r"]==y["r"],"Different free-step grids")
    for name,left in x.items():
        low=(x["ir_lo"],y["ir_lo"]) if name in ("E","E_1") else None
        yield dict(time_lo_s=t[1],trial_time_s=u[0],trial_time_lo_s=u[1],offset_s=difference(u,t),
                   **differences(t[0],name,left,y[name],low))


def analyze(folder,out,start,stop,repeat):
    root=folder/"reference"
    pin=root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(start,stop+1))
    meta=json.loads((root/"provenance.json").read_text())
    for name in SOURCES:
        check(file_digest(root/"source"/name)==meta["files"][name],"Wrong solver source")
    cfg,r,bath,grid=ray_grid(checkpoint(root,0))
    prev=next(iter(records(pin/"diagnostics.csv")))
    check(float(prev["step"])==start,"Wrong start")
    managed=reference_window(pin,start,stop,slice_clock=stamp(prev,"time"))
    path=folder/"adaptive"
    def trial_file(step):
        return path/f"trial-{step}.h5"
    trial,end=trajectory(root,path,start,prev,managed,warm=True)
    same_state(checkpoint(root,start+1),trial_file(start+1))
    cold_start(trial[0],managed[0],"newton")
    choices=list(audit_choices(path,trial))
    work=list(costs(managed[1:],trial[1:]))
    check(abs(work[0]["duration_s"]-work[1]["duration_s"])<=math.ulp(work[0]["duration_s"]),
          "Different physical duration")
    checks=[]
    for case,steps in (("managed",managed),("adaptive",trial)):
        for row in steps:
            step=int(row["step"])
            snap=checkpoint(root,step) if case=="managed" else trial_file(step)
            raw,t,state=read(snap,precise=True)
            check(cfg==raw and r==state["r"] and t==stamp(row,"time"),"Wrong snapshot")
            checks.append(dict(case=case,step=step,
                **balance(bath,grid,history(snap,len(grid)),state["E_1"],state["ir_lo"])))
    restart=folder/"restart"
    # Trial includes the warm step, choices begin one step later.
    pos=repeat-(start+1)
    check(pos<len(trial),"Restart beyond adaptive trial")
    prior,index=trial[pos-1:pos+1]
    retried,file=trajectory(root,restart,repeat-1,prior,[index],anchor=trial_file(repeat-1))
    same_state(file,trial_file(repeat))
    cold_start(retried[0],index,"accepted_newton")
    decision,=records(restart/"choices.csv")
    repeated=selection(retried[0],decision,list(records(restart/"direct.csv")))
    check(repeated==choices[pos-1],"Different post-restart selection")
    out.mkdir()
    save(out/"selection.csv",choices)
    save(out/"work.csv",work)
    # The common-clock cap can split the last interval. Compare the
    # same count of unconstrained steps too, retaining both durations.
    free=next((i for i,row in enumerate(choices) if row["capped"]),len(choices))
    free=min(free,len(managed)-1)
    if free:
        save(out/"free.csv",costs(managed[1:1+free],trial[1:1+free]))
        last=start+1+free
        save(out/"free_profile.csv",free_profile(checkpoint(root,last),trial_file(last)))
    save(out/"balance.csv",checks)
    save(out/"matched.csv",compare(checkpoint(root,stop),end))
    save(out/"restart.csv",[dict(**repeated,exact=True,transfers=retried[0]["transfers"],
                                 reuses=retried[0]["reuses"])])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture",action="store_true",help="Archive the managed reference only")
    parser.add_argument("--window",type=int,nargs=3,metavar=("WARM","STOP","RESTART"),
                        default=(489,501,496),help="Julia replay steps (default 489 501 496)")
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    start,stop,repeat=interval(*args.window)
    if args.capture:
        capture(args.source,args.output,start,stop)
    else:
        with localcontext() as ctx:
            ctx.prec=80
            analyze(args.source,args.output,start,stop,repeat)
