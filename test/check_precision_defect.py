"""Check continuum correction replays at identical physical clocks."""
from itertools import groupby
from math import fsum, sqrt
from pathlib import Path
import subprocess
import sys

from check_growth_window import trajectory
from check_thermal_grid import profiles
from check_hot_background import A_RAD, C
from compare_cloud_states import checkpoint_config, read
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def fluxes(initial,folder,steps,*,stage_files=False,endpoint_prefix="trial"):
    """Average only the gas-frame IR moment, without advection or pressure work."""
    radii,old=initial["r"],initial["F_1"]
    gamma=2-sqrt(2)
    c=(1-gamma)/(2-gamma)
    terms=[[] for _ in radii]
    def from_files():
        # These are stage-only states. Their clocks do not label physical endpoints.
        for s in steps:
            step=int(s["step"])
            _,_,stage=read(folder/f"tr-only-{step}.h5",precise=True)
            check(stage["r"]==radii,"Moving stage grid")
            yield step,stage["F_1"]
    groups=from_files() if stage_files else groupby(records(folder/"stage.csv"),lambda r:int(r["step"]))
    for s,(step,chunk) in zip(steps,groups,strict=True):
        check(step==int(s["step"]),"Wrong stage step")
        _,_,state=read(folder/f"{endpoint_prefix}-{step}.h5",precise=True)
        end=state["F_1"]
        for j,(r,row) in enumerate(zip(radii,chunk,strict=True)):
            if stage_files:
                tr=row
            else:
                check(int(row["face"])==j+1 and float(row["r"])==r and
                      float(row["endpoint"])==end[j],"Wrong flux face")
                tr=float(row["tr"])
            mean=(old[j]+tr)/2
            terms[j].append(float(s["dt_s"])*((1-c)*mean+c*end[j]))
        old=end
    duration=fsum(float(s["dt_s"]) for s in steps)
    return [fsum(q)/duration for q in terms],old


def peaks(config,initial,flux,parts,*,interior=True):
    """Locate the largest comoving flux differences and measure the local bath scale."""
    rad=checkpoint_config(config)["radiation"]
    check(rad["t_cmb"]==54.5 and rad["edges_ev"][0]==0.7551,"Unexpected IR group")
    bath=A_RAD*rad["t_cmb"]**4
    for left,right in zip(parts,parts[1:]):
        for field,a,b in zip(("mean","last"),flux[left],flux[right],strict=True):
            delta,j=max((abs(x-y),j) for j,(x,y) in enumerate(zip(a,b,strict=True)))
            if interior:
                check(0<j<len(a)-1,"Expected an interior maximum")
            # Identical profiles have no unique peak. A boundary
            # difference, if present, has only one adjacent gas shell.
            energy=initial["E_1"]
            yield dict(left=left,right=right,field=field,face=j+1 if delta else None,r_cm=initial["r"][j] if delta else None,
                       change=delta,relative=delta/max(map(abs,b)),over_c_bath=delta/(C*bath),
                       inner_initial=energy[j-1]/bath if j and delta else None,
                       outer_initial=energy[j]/bath if j<len(energy) and delta else None)


def report(root,data,out,start,parts,*,span=2,compare_profiles=profiles,observed=True):
    pin=root/"pin"
    diag=list(records(pin/"diagnostics.csv"))
    first=int(float(diag[0]["step"]))
    finish=start+span
    pinned_provenance(root,pin/"prefix.sha256",range(start,finish+1))
    previous,=[s for s in diag if float(s["step"])==start]
    t=stamp(previous,"time")
    ref=reference_window(pin,first,finish,slice_clock=stamp(diag[0],"time"))[-span:]
    original=summary("managed",ref)
    duration=original["duration_s"]
    work=[original]
    paths={"managed":checkpoint(root,finish)}
    diagnostics=[]
    delta=[]
    flux={}
    config,_,initial=read(checkpoint(root,start),precise=True)
    for p in parts:
        folder=data/str(p)
        goals=[clock_after(t,duration*i/p) for i in range(1,p+1)]
        steps,path=trajectory(root,folder,start,previous,ref,targets=goals)
        if p==2:
            restarted=data/"restart"/path.name
            subprocess.run(["h5diff","-q",path,restarted],check=True)
        costs=list(records(folder/"cost.csv"))
        item=summary(str(p),steps)
        flux[p]=fluxes(initial,folder,steps)
        check(item["duration_s"]==duration,"Different step duration sum")
        work.append(item)
        path_events=folder/"defect.csv"
        trials=list(records(path_events)) if path_events.exists() else []
        for s in trials:
            check(float(s["prev"])>1 and 0<float(s["step"])<=float(s["change"])<=1e-6,
                  "Invalid second correction")
        diagnostics.append(dict(parts=p,trials=len(trials),
                                gas_pass=sum(float(s["post"])<=1 for s in trials),
                                peak_before=max((float(s["prev"]) for s in trials),default=None),
                                peak_after=max((float(s["post"]) for s in trials),default=None),
                                max_error=max(float(s["err_est"]) for s in steps),
                                compile_s=fsum(float(s["compile_s"]) for s in costs),
                                peak_rss_bytes=max(int(s["peak_rss_bytes"]) for s in costs)))
        for left in ("managed",str(p//2)):
            if left in paths:
                for row in compare_profiles(paths[left],path):
                    delta.append(dict(left=left,right=p,**row))
        paths[str(p)]=path
    out.mkdir()
    save(out/"work.csv",work)
    if observed:
        save(out/"corrections.csv",diagnostics)
    else:
        # No observer on intermediate corrections. Do not report a zero count.
        save(out/"timing.csv",({k:r[k] for k in ("parts","max_error","compile_s","peak_rss_bytes")}
                               for r in diagnostics))
    save(out/"profiles.csv",delta)
    if len(parts)>1:
        save(out/"peak.csv",peaks(config,initial,flux,parts))
    save(out/"flux.csv",(dict(face=j+1,r=r,**{f"{label}_{p}":flux[p][i][j]
                        for p in parts for i,label in enumerate(("mean","last"))})
                        for j,r in enumerate(initial["r"])))
    return paths,flux


def paired(root,data,out,finish):
    start=finish-1
    parts=(1,2,4)
    out.mkdir()
    path={}
    flux={}
    costs=[]
    for name in ("original","candidate"):
        folder=data/name
        path[name],flux[name]=report(root,folder,out/name,start,parts,span=1)
        for p in parts:
            rows=list(records(folder/str(p)/"sequence.csv"))
            check(len(rows)==p and all(int(r["goal"])==i for i,r in enumerate(rows,1)),
                  "Extra adaptive substeps invalidate the equal-partition comparison")
            amounts={k:sum(int(s[k]) for s in rows) for k in
                     ("accepted_newton","gmres","thermal_trials","thermal_accepted","transfers","reuses")}
            if name=="original" and p==1:
                subprocess.run(["h5diff","-q",path[name]["managed"],path[name]["1"]],check=True)
            costs.append(dict(solver=name,parts=p,dt=float(rows[0]["dt_s"]),
                              next_s=float(rows[-1]["next_s"]),**amounts))
    save(out/"iterations.csv",costs)
    save(out/"profiles.csv",(dict(parts=p,**r) for p in parts
         for r in profiles(path["original"][str(p)],path["candidate"][str(p)])))
    cfg,_,initial=read(checkpoint(root,start),precise=True)
    save(out/"peak.csv",(dict(parts=p,**r) for p in parts
         for r in peaks(cfg,initial,{name:series[p] for name,series in flux.items()},
                        ("original","candidate"),interior=False)))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("This audit requires assertions")
    if sys.argv[1]=="--paired":
        paired(*map(Path,sys.argv[2:5]),int(sys.argv[5]))
        raise SystemExit
    root,second,data,out=map(Path,sys.argv[1:])
    out.mkdir()
    report(root,data/"original",out/"original",1196,(1,2,4))
    report(second,data/"later",out/"later",1240,(1,2))
