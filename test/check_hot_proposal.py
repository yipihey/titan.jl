"""Audit the first short hot step in Run 97 and compare equal-time replays."""
import argparse
from itertools import groupby
import json
import math
from pathlib import Path
import shutil
import tomllib
from types import SimpleNamespace

from check_growth_window import trajectory
from check_lw_cycle import estimates
from check_lw_dose import measure as dose
from check_lw_limits import endpoint_sensitivity
from check_lw_retry_terms import omit_group
from check_native_cloud_lw import attempts, stopping_counts
from check_thermal_retry import measure
from cloud_prefix import attributes, clock_after, file_digest, pinned_provenance
from cloud_retry_cost import GAMMA, C2
from cloud_slice import archive
from cloud_spectrum import checkpoint, check
from compare_cloud_states import check_enabled, compare, checkpoint_config, read
from compare_projection_window import records, reference_window, save, summary
from lw_budget import band
from refinement_cost import remaining, stamp

START = 679
SOURCES = ("NewtonKrylov.jl","ErrorControl.jl","NewtonScaling.jl","ThermalClosure.jl")


def capture(run,out):
    first=checkpoint(run,START)
    dt=float(attributes(first,"/meta/dt_next")[0])
    old=None
    for row in records(run/"solver.csv"):
        step=int(row["step"])
        if step==START:
            old=stamp(row,"time")
        if old is not None and stamp(row,"time")>=clock_after(old,dt):
            break
    else:
        raise ValueError("Need the upper checkpoint bracketing the proposal")
    capture_interval(run,START,step,out)


def capture_interval(run,start,stop,out):
    archive(run,start,stop,out)
    for name in SOURCES:
        path=Path("source/src/solver")/name
        (out/path).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(run/path,out/path)


def reference(root):
    pin=root/"pin"
    meta=json.loads((root/"provenance.json").read_text())
    check(meta["git"]=="829094450a96063e1a686579ca0192a8c74091a2","Wrong reference solver")
    for name in SOURCES:
        path="src/solver/"+name
        check(file_digest(root/"source"/path)==meta["files"][path],"Unexpected source")
    first,*later=records(pin/"diagnostics.csv")
    check(float(first["step"])==START,"Wrong handoff")
    end=int(float(later[-1]["step"]))
    pinned_provenance(root,pin/"prefix.sha256",range(START,end+1))
    t=stamp(first,"time")
    dt=float(attributes(checkpoint(root,START),"/meta/dt_next")[0])
    ref=reference_window(pin,START,end,slice_clock=t)
    check(stamp(ref[-2],"time")<clock_after(t,dt)<stamp(ref[-1],"time"),"Unbracketed proposal")
    return first,dt,ref


def observed(folder,row,dt,tol):
    case,=records(folder/"summary.csv")
    errors=list(records(folder/"errors.csv"))
    changes=list(records(folder/"updates.csv"))
    check(all(r["label"]=="r97" and r["step"]==row["step"] for r in [case,*errors,*changes]),
          "Different observed step")
    check(float(case["proposal"])==dt and float(case["dt"])==float(row["dt_s"]) and
          float(case["tol"])==tol and int(case["updates"])==len(changes) and
          int(case["gmres"])==int(row["gmres"]) and float(case["emax"])==float(row["error_estimate"]),
          "Replay disagrees with the managed step")
    check(int(row["rejected_newton"])==1 and row["next_limiter"]=="newton_retry" and
          float(errors[0]["dt"])==dt/2,"Expected an initial nonlinear rejection")
    scale={.5:GAMMA,1.:C2}
    def within(r):
        return float(r["dt"])==scale[float(r["theta"])]*dt
    early=[r for r in changes if within(r)]
    full=[r for r in changes if not within(r)]
    yield dict(dt_s=dt,result="nonlinear_retry",winner=None,shell=None,error=None,
               lw_error=None,without_lw=None,updates=len(early),**stopping_counts(early,tol))
    next_dt=dt/2
    for r in attempts(row,errors,full,tol):
        h=r["dt_s"]
        peak,=(v for v in errors if float(v["dt"])==h and v["family"]==r["winner"])
        check(abs(h-next_dt)<=2*math.ulp(next_dt),"Inconsistent retry duration")
        # Julia may round the inverse square root before multiplication.
        next_dt=h*max(.2,min(.7,.8/math.sqrt(r["error"])))
        yield dict(dt_s=h,result="accepted" if r["accepted"] else "error_retry",
                   winner=r["winner"],shell=int(peak["k"]),error=r["error"],lw_error=r["lw_error"],
                   without_lw=r["without_lw"],updates=r["newton"],
                   **{k:r[k] for k in ("lw_largest","lw_only_update","lw_only_residual")})


def explain(data,out):
    root=data/"r97"
    first,dt,ref=reference(root)
    cfg=tomllib.loads((root/"config.toml").read_text())
    rows=list(observed(data/"observe",ref[0],dt,cfg["solver"]["newton_tol"]))
    mid=[r for r in records(root/"pin/radiation_midpoints.csv") if int(r["step"])==START+1]
    check(all(r["retry"]=="false" for r in mid) and
          [float(r["dt_s"]) for r in mid]==[r["dt_s"] for r in rows[1:]],"Different midpoint checks")
    save(out/"attempts.csv",rows)
    return first,dt,ref


def targets(t,dt,n):
    check(n in (1,2,4) and 0<dt<math.inf,"Unknown time grid")
    times=[clock_after(t,dt*(i/n)) for i in range(1,n+1)]
    check(t<times[0] and all(a<b for a,b in zip(times,times[1:])),"Repeated clock")
    return times


def gas_checks(data,first,dt,ref):
    """Reconstruct every gas check on the failed stage, shell by shell."""
    root=data/"r97"
    folder=data/"control"
    cfg=tomllib.loads((root/"config.toml").read_text())["solver"]
    count=cfg["newton_max_iter"]
    nz=int(float(first["nz"]))
    steps,_=trajectory(root,folder,START,first,ref[:1])
    row,=steps
    check(all(row[key]==ref[0][key] for key in ("gmres","rejected_error","rejected_newton","dt_s")),
          "Different control history")
    changes=list(records(folder/"updates.csv"))
    expected=[{k:v for k,v in r.items() if k!="label"} for r in records(data/"observe/updates.csv")]
    check(changes==expected,"Newton observations changed the step")
    returns=list(records(folder/"returns.csv"))
    failed=[r for r in returns if float(r["dt"])==GAMMA*dt and float(r["theta"])==.5]
    check(len(failed)==count and returns[:count]==failed and
          all(int(r["call"])==i and r["converged"]=="true" for i,r in enumerate(failed,1)),
          "Different nonlinear exit")
    rows=list(records(folder/"gates.csv"))
    passed=set()
    measured={}
    for number,group in groupby(rows,lambda r:int(r["call"])):
        trial=list(group)
        check(max(measured,default=0)<number<=len(returns) and len(trial) in (nz,2*nz),
              "Unordered or partial thermal trial")
        call=returns[number-1]
        before,after=trial[:nz],trial[nz:]
        raw=measure(before,call,nz,cfg["newton_tol"],"before")
        check(raw["failures"]>0,"Unnecessary correction")
        fixed=None
        if after:
            fixed=measure(after,call,nz,cfg["newton_tol"],"after")
            check(all(a["combined"]==b["combined"] and a["E1"]==b["E1"] for a,b in zip(before,after)),
                  "Changed equation or IR energy")
            if fixed["failures"]==0:
                passed.add(number)
        measured[number]=(raw,fixed,after)
    # A trial can encounter other checks after the gas test. Infer that
    # every pass was used only when the independent total accounts for all.
    check(len(measured)==int(row["thermal_trials"]) and len(passed)==int(row["thermal_accepted"]),
          "Unexplained thermal decisions")
    pos=0
    for i,call in enumerate(failed):
        raw,fixed,after=measured[i+1]
        check(fixed is not None,"Expected a trial before every refresh")
        pos+=int(call["niters"])
        check(changes[pos-1]["gmres_total"]==call["gmres"] and changes[pos-1]["dt"]==call["dt"],
              "Wrong Newton return")
        yield dict(call=i+1,iterations=call["niters"],gmres_total=call["gmres"],
                   before=raw["ratio"],**fixed,**omit_group(after))
    check(float(changes[pos]["dt"])<GAMMA*dt,"Expected a shorter step")


def exposures(start,paths,dt):
    """Use the same physical interval for each fixed endpoint sensitivity."""
    def snapshot(path):
        cfg,t,state=read(path,precise=True)
        return SimpleNamespace(config=checkpoint_config(cfg),time=t,state=state)
    old=snapshot(start)
    group,factor=band(old.config["radiation"]["edges_ev"])
    for name,path in paths.items():
        new=snapshot(path)
        check(group==3 and new.config["radiation"]["edges_ev"]==old.config["radiation"]["edges_ev"]
              and new.time==clock_after(old.time,dt) and new.state["r"]==old.state["r"],
              "Changed LW comparison")
        envelope=dose(START+1,dt,old,new)
        free=dt*factor*max(max(s.state["E_3"]) for s in (old,new))
        end=endpoint_sensitivity(new,dt)
        check(end["exposure"]==envelope["end"] and free>=envelope["peak"]>=envelope["in_range"]>=0,
              "Invalid LW sensitivity")
        yield dict(path=name,dt_s=dt,unshielded=free,shielded=envelope["peak"],
                   in_range=envelope["in_range"],hot=envelope["hot"],**end)


def face_history(start,t,steps,files,label,*,origin=START,epoch=None):
    """Track the IR face between shells 31 and 32 along each accepted path."""
    last=t if epoch is None else epoch
    for row,path in zip([None,*steps],[start,*files],strict=True):
        _,time,s=read(path,precise=True)
        if row is None:
            check(time==last,"Off-clock start")
        else:
            check(time==stamp(row,"time")==clock_after(last,float(row["dt_s"])),"Off-clock face")
        last=time
        yield dict(path=label,step=origin if row is None else int(row["step"]),
                   elapsed_s=remaining(t,time),flux32=s["F_1"][31],
                   E31=s["E_1"][30],E32=s["E_1"][31],T32=s["T"][31],rho32=s["rho"][31],
                   centre_K=s["T"][0],dt_s=row and row["dt_s"],
                   rejected_newton=row and row["rejected_newton"],rejected_error=row and row["rejected_error"])


def continuous(data,t,finish):
    """Actual Run 98 endpoints, with no landing constraint or interpolation."""
    run=data/"r98"
    pin=run/"pin"
    pinned_provenance(run,pin/"prefix.sha256",range(648,655))
    check(json.loads((run/"provenance.json").read_text())["git"]==
          "c65077b53d199de2a43b4af495bbd7a31755e6ea","Wrong continuous solver")
    base,_,x=read(checkpoint(data/"r97",START),precise=True)
    cfg,epoch,y=read(checkpoint(run,648),precise=True)
    check_enabled(checkpoint_config(base),checkpoint_config(cfg),"radiation","reconstruct_ir")
    check(x["r"]==y["r"],"Different mesh")
    steps=reference_window(pin,648,654,slice_clock=epoch)
    check(stamp(steps[0],"time")<t<stamp(steps[1],"time")<finish<stamp(steps[2],"time"),
          "Wrong continuous interval")
    return face_history(checkpoint(run,648),t,steps,[checkpoint(run,k) for k in range(649,655)],
                        "run98",origin=648,epoch=epoch)


def compare_trials(data,out,first,dt,ref,*,refine=False):
    root=data/"r97"
    save(out/"gates.csv",gas_checks(data,first,dt,ref))
    t=stamp(first,"time")
    finish=clock_after(t,dt)
    goal=[dict(time_s=finish[0],time_lo_s=finish[1])]
    prev=ref[-2]
    landing,end=trajectory(root,data/"control/landing",int(prev["step"]),prev,goal)
    work=[]
    def budget(name,steps,thermal):
        row=summary(name,steps)
        del row["wall_s"]  # Cold compilation, scheduling pauses and warm managed work.
        check(abs(row["duration_s"]-dt)<=math.ulp(dt),"Duration mismatch")
        counts={k:sum(int(r[k]) for r in steps) if thermal else None
                for k in ("thermal_trials","thermal_accepted")}
        work.append(dict(**row,**counts))
    start=checkpoint(root,START)
    original=ref[:-1]+landing
    budget("reference",original,False)
    files=[checkpoint(root,int(r["step"])) for r in ref[:-1]]
    files.extend(data/"control/landing"/f"trial-{r['step']}.h5" for r in landing)
    faces=list(face_history(start,t,original,files,"reference"))
    # Compare the two artificial final caps with the original next step.
    faces.extend(face_history(checkpoint(root,int(prev["step"])),t,ref[-1:],
                              [checkpoint(root,int(ref[-1]["step"]))],"run97",
                              origin=int(prev["step"]),epoch=stamp(prev,"time")))
    faces.extend(continuous(data,t,finish))
    paths={"reference":end}
    errors=[]
    for mode in ("constant","shape"):
        grids=(1,2,4) if refine else ((1,2) if mode=="shape" else (1,))
        for n in grids:
            label=f"{mode}-{n}"
            folder=data/"trials"/label
            steps,final=trajectory(root,folder,START,first,goal,targets=targets(t,dt,n),
                                   reconstruct_ir=mode=="shape")
            check(all(0<=int(s["thermal_accepted"])<=int(s["thermal_trials"]) for s in steps),
                  "Invalid thermal corrections")
            errors.extend(estimates(folder))
            budget(label,steps,True)
            files=[folder/f"trial-{r['step']}.h5" for r in steps]
            faces.extend(face_history(start,t,steps,files,label))
            paths[label]=final
    def profiles():
        pairs=[("reference",name) for name in paths if name!="reference"]
        pairs.extend((f"{m}-{n}",f"{m}-{2*n}") for m in ("constant","shape")
                     for n in (1,2) if f"{m}-{2*n}" in paths)
        for a,b in pairs:
            for r in compare(paths[a],paths[b],reconstruct_ir=a=="reference" and b.startswith("shape")):
                yield dict(base=a,trial=b,**r)
    save(out/"work.csv",work)
    save(out/"faces.csv",faces)
    save(out/"exposure.csv",exposures(checkpoint(root,START),paths,dt))
    save(out/"profiles.csv",profiles())
    save(out/"estimates.csv",errors)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["capture","recovery","trace","compare","refine"])
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    if args.mode=="capture":
        capture(args.source,args.out)
    elif args.mode=="recovery":
        capture_interval(args.source,660,668,args.out)
    else:
        args.out.mkdir()
        observed_case=explain(args.source,args.out)
        if args.mode in ("compare","refine"):
            compare_trials(args.source,args.out,*observed_case,refine=args.mode=="refine")
